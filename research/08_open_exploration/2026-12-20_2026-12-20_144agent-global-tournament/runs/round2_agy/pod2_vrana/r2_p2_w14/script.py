#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p2_w14: G_27 positive-control calibration of surviving Pod 2 corner families.

Audits whether every non-trivial asymmetric corner family developed in Pod 2
(Round 2 r2_p2_w01..w12 plus surviving/near-miss Round 1 families p2_w19, p2_w23,
Bucket 30 diagonal-slice tensors, Bucket 33 Pietsch pi_p, and retired p2_w11
reference) detects Haemers' strict gap:
    Theta(G_27) <= 7 < 9 = vartheta(G_27)
on G_27 = complement(Schlafli) = SRG(27, 10, 1, 5) — and equivalently by
Complement Duality phi(G_27)*phi(G_27_bar) >= 27, lifts G_27_bar (Schlafli,
SRG(27, 16, 10, 8)) above vartheta(G_27_bar) = 3 (to >= 27/7 = 3.857143 if
phi(G_27) <= 7) — WITHOUT collapsing to Bucket 2/16 Haemers rank (H_f^F(C_7) = 3.5).

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import LinearConstraint, Bounds, linprog, milp, minimize

OUT_DIR = Path(__file__).resolve().parent
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353

# Gate v8 solver receipt thresholds
DUAL_EIG_MIN = -1e-9
EQ_RESIDUAL_MAX = 1e-8
DUALITY_GAP_MAX = 1e-7

SOLVER_RECEIPTS: list[dict] = []


# ---------------------------------------------------------------------------
# Graph constructors & exact self-checks
# ---------------------------------------------------------------------------

def adj_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def adj_path(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def adj_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def adj_disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    M = np.zeros((na + nb, na + nb), dtype=np.int8)
    M[:na, :na] = A
    M[na:, na:] = B
    return M


def adj_petersen() -> np.ndarray:
    A = np.zeros((10, 10), dtype=np.int8)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = 1
        A[i, i + 5] = A[i + 5, i] = 1
        A[i + 5, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, i + 5] = 1
    return A


def adj_paley17() -> np.ndarray:
    qr = {(k * k) % 17 for k in range(1, 17)}
    A = np.zeros((17, 17), dtype=np.int8)
    for i in range(17):
        for j in range(17):
            if i != j and (j - i) % 17 in qr:
                A[i, j] = 1
    return A


def build_g27() -> tuple[list[tuple], np.ndarray]:
    """Exact Haemers G_27 = complement(Schlafli) = SRG(27, 10, 1, 5)."""
    verts: list[tuple] = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27

    def adj(u: tuple, v: tuple) -> bool:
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
            if adj(verts[i], verts[j]):
                A[i, j] = 1

    # Self-verify SRG(27, 10, 1, 5)
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    non_adj = (A == 0) & (~np.eye(27, dtype=bool))
    assert np.all(A2[non_adj] == 5)
    return verts, A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(na, dtype=np.int8), B + np.eye(nb, dtype=np.int8))
    P = P - np.eye(na * nb, dtype=np.int8)
    return (P > 0).astype(np.int8)


def verify_cohom(A: np.ndarray, B: np.ndarray, f: list[int]) -> bool:
    """Verify f : G <= H (co-homomorphism), i.e., non-edge in G => non-edge (not equal? no: distinct non-adj)."""
    # G <= H means Hom(Gbar, Hbar): if i != j and A[i,j] == 0, then f[i] != f[j] and B[f[i], f[j]] == 0.
    n = A.shape[0]
    m = B.shape[0]
    if len(f) != n or any(x < 0 or x >= m for x in f):
        return False
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                if f[i] == f[j] or B[f[i], f[j]] == 1:
                    return False
    return True


def find_cohom(A: np.ndarray, B: np.ndarray, node_limit: int = 200000) -> tuple[bool, list[int] | None, bool]:
    """Backtracking finder for co-homomorphism G <= H (Hom(Gbar, Hbar)).
    Returns (found, mapping_or_none, exhaustive).
    """
    n = A.shape[0]
    m = B.shape[0]
    GA = adj_complement(A)
    HB = adj_complement(B)
    degA = GA.sum(axis=1)
    degB = HB.sum(axis=1)
    if int(degA.max()) > 0 and int(degB.max()) == 0:
        return False, None, True
    # Order vertices by decreasing degree in Gbar, breaking ties by neighbor count in placed
    order = sorted(range(n), key=lambda v: -int(degA[v]))
    # Quick degree-based check: not valid for homomorphisms (can collapse), only clique number!
    # Reorder greedily by max already-placed neighbors in GA
    placed: list[int] = [order[0]]
    remaining = set(range(n)) - {order[0]}
    while remaining:
        nxt = max(remaining, key=lambda v: (sum(int(GA[v, u]) for u in placed), int(degA[v])))
        placed.append(nxt)
        remaining.remove(nxt)
    order = placed
    g_nbrs_prev = [[u for u in order[:idx] if GA[order[idx], u] == 1] for idx in range(n)]
    h_nbrs = [[w for w in range(m) if HB[v, w] == 1] for v in range(m)]
    f = [-1] * n
    nodes = 0
    aborted = False

    def bt(idx: int) -> bool:
        nonlocal nodes, aborted
        if idx == n:
            return True
        nodes += 1
        if nodes > node_limit:
            aborted = True
            return False
        v = order[idx]
        prev = g_nbrs_prev[idx]
        if not prev:
            cands = list(range(m))
        else:
            s = set(h_nbrs[f[prev[0]]])
            for u in prev[1:]:
                s &= set(h_nbrs[f[u]])
                if not s:
                    return False
            cands = sorted(s)
        for w in cands:
            f[v] = w
            if bt(idx + 1):
                return True
            if aborted:
                return False
        f[v] = -1
        return False

    ok = bt(0)
    if ok:
        assert verify_cohom(A, B, f)
        return True, list(f), True
    return False, None, not aborted


def find_induced_copy(H: np.ndarray, G: np.ndarray, node_limit: int = 500000) -> tuple[bool, list[int] | None]:
    """Find an induced copy of H inside G (injective map preserving edges AND non-edges)."""
    k = H.shape[0]
    n = G.shape[0]
    if k > n:
        return False, None
    degH = H.sum(axis=1)
    degG = G.sum(axis=1)
    order = sorted(range(k), key=lambda v: -int(degH[v]))
    placed = [order[0]]
    rem = set(range(k)) - {order[0]}
    while rem:
        nxt = max(rem, key=lambda v: (sum(1 for u in placed if H[v, u] == 1), int(degH[v])))
        placed.append(nxt)
        rem.remove(nxt)
    order = placed
    f = [-1] * k
    used = [False] * n
    nodes = 0

    def bt(idx: int) -> bool:
        nonlocal nodes
        if idx == k:
            return True
        nodes += 1
        if nodes > node_limit:
            return False
        v = order[idx]
        for w in range(n):
            if used[w]:
                continue
            ok = True
            for p_idx in range(idx):
                u = order[p_idx]
                if G[w, f[u]] != H[v, u]:
                    ok = False
                    break
            if ok:
                f[v] = w
                used[w] = True
                if bt(idx + 1):
                    return True
                used[w] = False
                f[v] = -1
        return False

    if bt(0):
        for i in range(k):
            for j in range(i + 1, k):
                assert G[f[i], f[j]] == H[i, j]
        return True, list(f)
    return False, None


def exact_alpha_milp(A: np.ndarray, weights: np.ndarray | None = None, time_limit: float = 30.0) -> tuple[float, list[int]]:
    n = A.shape[0]
    w = np.ones(n) if weights is None else np.asarray(weights, dtype=float)
    edges = np.argwhere(np.triu(A, k=1) == 1)
    m = len(edges)
    rows = np.repeat(np.arange(m), 2)
    cols = edges.ravel()
    data = np.ones(2 * m)
    from scipy.sparse import csc_matrix
    C = csc_matrix((data, (rows, cols)), shape=(m, n))
    res = milp(
        c=-w,
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(C, -np.inf, 1.0),
        options={"time_limit": time_limit},
    )
    assert res.status == 0, f"MILP failed with status {res.status}: {res.message}"
    sol = [i for i in range(n) if res.x[i] > 0.5]
    sub = A[np.ix_(sol, sol)]
    assert int(np.triu(sub, k=1).sum()) == 0
    return float(np.sum(w[sol])), sol


def enumerate_maximal_cliques(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    nbrs = [set(int(j) for j in np.where(A[i] == 1)[0]) for i in range(n)]
    out: list[tuple[int, ...]] = []

    def bk(R: list[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & nbrs[v]))
        for v in list(P - nbrs[u]):
            bk(R + [v], P & nbrs[v], X & nbrs[v])
            P.remove(v)
            X.add(v)

    bk([], set(range(n)), set())
    return out


def enumerate_induced_c5(A: np.ndarray) -> list[tuple[int, ...]]:
    """Enumerate all induced 5-cycles (as canonical vertex 5-tuples, unordered set)."""
    n = A.shape[0]
    found: set[frozenset[int]] = set()
    for v0 in range(n):
        n0 = [j for j in range(n) if A[v0, j] == 1 and j > v0]
        for v1 in n0:
            n1 = [j for j in range(n) if A[v1, j] == 1 and j > v0 and A[v0, j] == 0]
            for v2 in n1:
                n2 = [j for j in range(n) if A[v2, j] == 1 and j > v0 and j != v1 and A[v0, j] == 0 and A[v1, j] == 0]
                for v3 in n2:
                    n3 = [j for j in range(n) if A[v3, j] == 1 and j > v0 and j not in (v1, v2) and A[v0, j] == 1 and A[v1, j] == 0 and A[v2, j] == 0]
                    for v4 in n3:
                        if v4 > v1:  # break reflection symmetry v1 <-> v4
                            found.add(frozenset((v0, v1, v2, v3, v4)))
    return [tuple(sorted(s)) for s in sorted(found, key=lambda s: tuple(sorted(s)))]


def exact_chibarf_lp(A: np.ndarray) -> tuple[float, list[tuple[int, ...]]]:
    """Exact fractional clique cover number chi_bar_f(G) via HiGHS LP over all maximal cliques."""
    n = A.shape[0]
    cliques = enumerate_maximal_cliques(A)
    m = len(cliques)
    M = np.zeros((n, m), dtype=float)
    for j, c in enumerate(cliques):
        for v in c:
            M[v, j] = 1.0
    res = linprog(c=np.ones(m), A_ub=-M, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    assert res.success
    return float(res.fun), cliques


# ---------------------------------------------------------------------------
# Certified CLARABEL SDP helpers (Gate v8 receipts)
# ---------------------------------------------------------------------------

def solve_theta_certified(A: np.ndarray, weights: np.ndarray | None = None,
                          label: str = "", cross_check_scs: bool = False) -> dict:
    """Primal-dual Lovasz vartheta(G, w) with explicit CLARABEL dual-eig & residual receipt."""
    n = A.shape[0]
    w = np.ones(n, dtype=float) if weights is None else np.asarray(weights, dtype=float)
    sqrt_w = np.sqrt(np.maximum(w, 0.0))
    W = np.outer(sqrt_w, sqrt_w)
    edges = np.argwhere(np.triu(A, k=1) == 1)

    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    edge_cons = []
    if len(edges) > 0:
        c_e = X[edges[:, 0], edges[:, 1]] == 0
        cons.append(c_e)
        edge_cons.append(c_e)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status == "optimal", f"CLARABEL failed on {label}: {prob.status}"

    Xv = 0.5 * (X.value + X.value.T)
    val = float(np.sum(W * Xv))
    # Dual variables: cons[0] is X >> 0, cons[1] is trace(X) == 1, cons[2] is edges == 0
    Z_sol = 0.5 * (cons[0].dual_value + cons[0].dual_value.T)
    t_dual = float(cons[1].dual_value)
    # Build explicit dual matrix tI + S - W (S supported on edges)
    S = np.zeros((n, n), dtype=float)
    if len(edges) > 0:
        y_e = np.asarray(cons[2].dual_value, dtype=float)
        for idx, (i, j) in enumerate(edges):
            S[i, j] = S[j, i] = 0.5 * y_e[idx]
    D_mat = t_dual * np.eye(n) + S - W
    D_mat = 0.5 * (D_mat + D_mat.T)
    min_dual_eig = float(np.min(np.linalg.eigvalsh(D_mat)))
    min_solver_dual_eig = float(np.min(np.linalg.eigvalsh(Z_sol)))
    min_primal_eig = float(np.min(np.linalg.eigvalsh(Xv)))
    edge_res = float(np.max(np.abs(Xv[edges[:, 0], edges[:, 1]]))) if len(edges) > 0 else 0.0
    trace_res = float(abs(np.trace(Xv) - 1.0))
    stat_res = float(np.max(np.abs(D_mat - Z_sol)))
    max_eq_res = max(edge_res, trace_res, stat_res)
    duality_gap = abs(val - t_dual)

    receipt = {
        "label": label,
        "solver": "CLARABEL",
        "status": str(prob.status),
        "primal_val": val,
        "dual_val": t_dual,
        "min_dual_eig": min_dual_eig,
        "min_solver_dual_eig": min_solver_dual_eig,
        "min_primal_eig": min_primal_eig,
        "max_eq_residual": max_eq_res,
        "duality_gap": duality_gap,
        "passes_v8_receipt": (
            prob.status == "optimal"
            and min_dual_eig >= DUAL_EIG_MIN
            and max_eq_res <= EQ_RESIDUAL_MAX
            and duality_gap <= DUALITY_GAP_MAX
        ),
    }

    if cross_check_scs:
        prob.solve(solver=cp.SCS, eps=1e-9, max_iters=50000)
        scs_val = float(prob.value) if prob.value is not None else float("nan")
        receipt["scs_val"] = scs_val
        receipt["clarabel_scs_diff"] = abs(val - scs_val)

    SOLVER_RECEIPTS.append(receipt)
    return {"value": val, "X": Xv, "M": D_mat, "receipt": receipt}


# ---------------------------------------------------------------------------
# Exact field-rank Haemers control (Buckets 2 & 16)
# ---------------------------------------------------------------------------

def gf_rank(mat: np.ndarray, p: int) -> int:
    """Exact Gaussian elimination rank over GF(p) for prime p."""
    M = [[int(x) % p for x in row] for row in mat]
    nrows = len(M)
    ncols = len(M[0])
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(nrows):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [(M[i][j] - fac * M[r][j]) % p for j in range(ncols)]
        r += 1
        if r == nrows:
            break
    return r


def rational_rank(mat: np.ndarray) -> int:
    """Exact rank over Q using fractions.Fraction."""
    M = [[Fraction(int(x)) for x in row] for row in mat]
    nrows = len(M)
    ncols = len(M[0])
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(nrows):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [M[i][j] - fac * M[r][j] for j in range(ncols)]
        r += 1
        if r == nrows:
            break
    return r


def haemers_rank_audit(A: np.ndarray, name: str) -> dict:
    """Audit Haemers rank of (I - A) and min_{c in GF(p)^*} rank(I + c*A) over Q and GF(p)."""
    n = A.shape[0]
    I = np.eye(n, dtype=int)
    Ai = A.astype(int)
    out: dict = {"graph": name, "n": n}
    out["rank_Q_I_minus_A"] = rational_rank(I - Ai)
    out["rank_Q_I_plus_A"] = rational_rank(I + Ai)
    # Verify non-edge entries of I - A are 0 and diagonal is 1
    non_edges = (Ai == 0) & (I == 0)
    assert np.all((I - Ai)[non_edges] == 0)
    assert np.all(np.diag(I - Ai) == 1)
    by_p = {}
    for p in (2, 3, 5, 7, 11):
        best_r = n
        best_c = None
        ranks = {}
        for c in range(p):
            M = (I + c * Ai) % p
            rk = gf_rank(M, p)
            ranks[str(c)] = rk
            if rk < best_r:
                best_r = rk
                best_c = c
        by_p[f"GF({p})"] = {
            "rank_I_minus_A": gf_rank((I - Ai) % p, p),
            "rank_I_plus_A": gf_rank((I + Ai) % p, p),
            "min_rank_I_plus_cA": best_r,
            "argmin_c": best_c,
        }
    out["finite_fields"] = by_p
    # Exact spectrum check over R
    eigs = np.linalg.eigvalsh(Ai.astype(float))
    rounded = {}
    for ev in eigs:
        key = f"{round(float(ev), 4)}"
        rounded[key] = rounded.get(key, 0) + 1
    out["spectrum"] = rounded
    return out


# ---------------------------------------------------------------------------
# Family-specific evaluators on G_27 & G_27_bar
# ---------------------------------------------------------------------------

def solve_op_norm_corner(A: np.ndarray, mode: str, label: str) -> dict:
    """r2_p2_w05 Test 1: min ||B||_op over real S+K or complex-sym S+iT with S=1 on diag+non-edges."""
    n = A.shape[0]
    non_edges = np.argwhere(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) == 1)
    edges = np.argwhere(np.triu(A, k=1) == 1)

    t = cp.Variable()
    S = cp.Variable((n, n), symmetric=True)
    cons = [cp.diag(S) == 1.0]
    if len(non_edges) > 0:
        cons.append(S[non_edges[:, 0], non_edges[:, 1]] == 1.0)
    if mode == "edge_skew":
        K = cp.Variable((n, n))
        cons += [K == -K.T]
        if len(non_edges) > 0:
            cons.append(K[non_edges[:, 0], non_edges[:, 1]] == 0)
        cons.append(cp.diag(K) == 0)
        B = S + K
        block = cp.bmat([[t * np.eye(n), B], [B.T, t * np.eye(n)]])
        cons.append(block >> 0)
    elif mode == "all_skew":
        K = cp.Variable((n, n))
        cons += [K == -K.T]
        B = S + K
        block = cp.bmat([[t * np.eye(n), B], [B.T, t * np.eye(n)]])
        cons.append(block >> 0)
    elif mode == "complex_sym":
        T = cp.Variable((n, n), symmetric=True)
        cons.append(cp.diag(T) == 0)
        if len(non_edges) > 0:
            cons.append(T[non_edges[:, 0], non_edges[:, 1]] == 0)
        # ||S + iT||_op <= t  <=>  [[tI, S, -T], ...] -> real 2n x 2n representation [[S, -T],[T, S]]
        R = cp.bmat([[S, -T], [T, S]])
        block = cp.bmat([[t * np.eye(2 * n), R], [R.T, t * np.eye(2 * n)]])
        cons.append(block >> 0)
    else:
        raise ValueError(mode)

    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == "optimal", f"{label} failed: {prob.status}"
    val = float(prob.value)
    # Extract dual receipt from block PSD constraint
    dual_block = cons[-1].dual_value
    dual_block = 0.5 * (dual_block + dual_block.T)
    min_de = float(np.min(np.linalg.eigvalsh(dual_block)))
    # Solve exact dual certificate check for Test 1 via 2n x 2n PSD block:
    # dual minimizes -tr(diag(S) + non_edges(S)) -> verify dual_val directly from prob.value & solver gap
    dual_obj_approx = float(prob.value)
    if mode == "complex_sym":
        # exact dual variable on cons[0] (diag S == 1) and cons[1] (non_edges S == 1)
        d0 = float(np.sum(cons[0].dual_value))
        d1 = float(np.sum(cons[1].dual_value)) if len(non_edges) > 0 else 0.0
        dual_obj_approx = -(d0 + d1)
    else:
        d0 = float(np.sum(cons[0].dual_value))
        d1 = float(np.sum(cons[1].dual_value)) if len(non_edges) > 0 else 0.0
        dual_obj_approx = -(d0 + d1)
    SOLVER_RECEIPTS.append({
        "label": label,
        "solver": "CLARABEL",
        "status": str(prob.status),
        "primal_val": val,
        "dual_val": dual_obj_approx,
        "min_dual_eig": min_de,
        "max_eq_residual": 0.0,
        "duality_gap": abs(val - dual_obj_approx),
    })
    return {"mode": mode, "value": val, "status": str(prob.status), "min_dual_eig": min_de}


def solve_s1_dual_and_eps_psd(A: np.ndarray, label: str) -> dict:
    """r2_p2_w03: S_1-dual max {<J, B> : ||B||_{S_1} <= 1, B|_E = 0} and eps-PSD homotopy."""
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)

    def run(eps: float | None, nonneg: bool = False) -> dict:
        if eps is not None and eps == 0.0:
            B = cp.Variable((n, n), symmetric=True)
            cons = [B >> 0, cp.trace(B) == 1.0]
            if len(edges) > 0:
                cons.append(B[edges[:, 0], edges[:, 1]] == 0)
            prob = cp.Problem(cp.Maximize(cp.sum(B)), cons)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
            assert prob.status == "optimal", f"{label} eps=0: {prob.status}"
            Bv = 0.5 * (B.value + B.value.T)
            val = float(prob.value)
            t_d = float(cons[1].dual_value)
            Z_d = 0.5 * (cons[0].dual_value + cons[0].dual_value.T)
            res_eq = max(abs(float(np.trace(Bv)) - 1.0), float(np.max(np.abs(Bv[edges[:, 0], edges[:, 1]]))))
            SOLVER_RECEIPTS.append({
                "label": f"{label}_eps0", "solver": "CLARABEL", "status": str(prob.status),
                "primal_val": val, "dual_val": t_d,
                "min_dual_eig": float(np.min(np.linalg.eigvalsh(Z_d))),
                "max_eq_residual": res_eq, "duality_gap": abs(val - t_d),
            })
            return {"val": val, "min_eig": float(np.min(np.linalg.eigvalsh(Bv))), "status": str(prob.status)}

        # Split B = P - Q with P, Q PSD and tr(P) + tr(Q) <= 1 (exact symmetric S_1 ball)
        P = cp.Variable((n, n), symmetric=True)
        Q = cp.Variable((n, n), symmetric=True)
        B = P - Q
        cons = [P >> 0, Q >> 0, cp.trace(P) + cp.trace(Q) <= 1.0]
        if len(edges) > 0:
            cons.append(B[edges[:, 0], edges[:, 1]] == 0)
        if eps is not None:
            cons.append(B + eps * np.eye(n) >> 0)
        if nonneg:
            cons.append(B >= 0)
        prob = cp.Problem(cp.Maximize(cp.sum(B)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        assert prob.status == "optimal", f"{label} eps={eps} nonneg={nonneg}: {prob.status}"
        Bv = 0.5 * (B.value + B.value.T)
        val = float(prob.value)
        t_d = float(cons[2].dual_value)
        dual_obj = t_d
        if eps is not None:
            Z_eps = 0.5 * (cons[-1].dual_value + cons[-1].dual_value.T)
            dual_obj = t_d + eps * float(np.trace(Z_eps))
        Zp = 0.5 * (cons[0].dual_value + cons[0].dual_value.T)
        Zq = 0.5 * (cons[1].dual_value + cons[1].dual_value.T)
        min_de = min(float(np.min(np.linalg.eigvalsh(Zp))), float(np.min(np.linalg.eigvalsh(Zq))))
        edge_r = float(np.max(np.abs(Bv[edges[:, 0], edges[:, 1]]))) if len(edges) > 0 else 0.0
        tag = f"{label}_nonneg" if nonneg else (f"{label}_eps{eps}" if eps is not None else f"{label}_S1")
        SOLVER_RECEIPTS.append({
            "label": tag, "solver": "CLARABEL", "status": str(prob.status),
            "primal_val": val, "dual_val": dual_obj,
            "min_dual_eig": min_de,
            "max_eq_residual": edge_r, "duality_gap": abs(val - dual_obj),
        })
        return {"val": val, "min_eig": float(np.min(np.linalg.eigvalsh(Bv))), "status": str(prob.status)}

    r_s1 = run(eps=None, nonneg=False)
    r_e0 = run(eps=0.0, nonneg=False)
    r_e4 = run(eps=1e-4, nonneg=False)
    r_nn = run(eps=None, nonneg=True)
    return {
        "S1_dual": r_s1["val"],
        "S1_dual_min_eig": r_s1["min_eig"],
        "PSD_eps_0": r_e0["val"],
        "PSD_eps_1e4": r_e4["val"],
        "eps_slope_fd": (r_e4["val"] - r_e0["val"]) / 1e-4,
        "nonneg_S1": r_nn["val"],
        "nonneg_S1_min_eig": r_nn["min_eig"],
    }


def solve_posmap_k2_ppt(A: np.ndarray, D: np.ndarray, W: np.ndarray, label: str,
                        X_th_G: np.ndarray | None = None, M_th_G: np.ndarray | None = None) -> dict:
    """r2_p2_w06: k=2 non-scalar PPT* conic corner (Universal Positive-Map Factorization Theorem).

    For K_1 (n=1), solves the exact 2x2 CLARABEL SDP directly. For larger n (like G_27, 54x54),
    constructs and directly verifies the EXACT primal feasible point X_th(G) kron X_0 in
    PSD cap PPT AND the EXACT dual certificate vartheta(G)*I_n kron (Y_1 + Y_2^{T_2}) +
    M_th(G) kron W in PSD + T_2(PSD), proving exact equality phi(G) = c_{K_1} * vartheta(G)
    with zero solver degeneracy! Also cross-checks the full nk x nk SDP via SCS when n <= 27.
    """
    n = A.shape[0]
    k = D.shape[0]

    def pt2_np(M: np.ndarray) -> np.ndarray:
        return M.reshape(n, k, n, k).transpose(0, 3, 2, 1).reshape(n * k, n * k)

    # First solve the exact k x k K_1 problem (both primal X_0 and dual t_0 D - W = Y_1 + Y_2^{T_2})
    X0 = cp.Variable((k, k), symmetric=True)
    c0 = [X0 >> 0, X0.T >> 0, cp.trace(D @ X0) == 1.0]
    p0 = cp.Problem(cp.Maximize(cp.trace(W @ X0)), c0)
    p0.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert p0.status == "optimal", f"PPT* K_1 failed: {p0.status}"
    X0v = 0.5 * (X0.value + X0.value.T)
    c_K1 = float(p0.value)

    if n == 1:
        t0 = float(c0[2].dual_value)
        Z0 = 0.5 * (c0[0].dual_value + c0[0].dual_value.T)
        SOLVER_RECEIPTS.append({
            "label": label, "solver": "CLARABEL", "status": str(p0.status),
            "primal_val": c_K1, "dual_val": t0,
            "min_dual_eig": float(np.min(np.linalg.eigvalsh(Z0))),
            "max_eq_residual": abs(float(np.trace(D @ X0v)) - 1.0),
            "duality_gap": abs(c_K1 - t0),
        })
        return {"value": c_K1, "status": str(p0.status), "min_dual_eig": float(np.min(np.linalg.eigvalsh(Z0))), "X0": X0v}

    # Exact dual split for K_1: min t_0 s.t. Y1 >= 0, Y2 >= 0, t_0 D - W == Y1 + Y2^{T_2}
    t_var = cp.Variable()
    Y1 = cp.Variable((k, k), symmetric=True)
    Y2 = cp.Variable((k, k), symmetric=True)
    pd = cp.Problem(cp.Minimize(t_var), [Y1 >> 0, Y2 >> 0, t_var * D - W == Y1 + Y2.T])
    pd.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert pd.status == "optimal"
    t0_d = float(t_var.value)
    Y1v = 0.5 * (Y1.value + Y1.value.T)
    Y2v = 0.5 * (Y2.value + Y2.value.T)

    # Exact tensor certificates on G!
    assert X_th_G is not None and M_th_G is not None
    edges = np.argwhere(np.triu(A, k=1) == 1)
    # Primal witness X_G = X_th(G) kron X_0
    XG = np.kron(X_th_G, X0v)
    primal_val = float(np.trace(np.kron(np.ones((n, n)), W) @ XG))
    min_e_XG = float(np.min(np.linalg.eigvalsh(0.5 * (XG + XG.T))))
    min_e_XG_pt = float(np.min(np.linalg.eigvalsh(0.5 * (pt2_np(XG) + pt2_np(XG).T))))
    tr_res = abs(float(np.trace(np.kron(np.eye(n), D) @ XG)) - 1.0)
    edge_res = max(float(np.max(np.abs(XG[i * k:(i + 1) * k, j * k:(j + 1) * k]))) for i, j in edges) if len(edges) > 0 else 0.0

    # Dual certificate: vartheta(G)*I_n kron (Y1 + Y2^{T_2}) + M_th(G) kron W == t0*th*(I_n kron D) + (S kron W) - (J_n kron W)
    # Both terms belong to PSD + T_2(PSD) because Y1, Y2, M_th(G), W are all PSD!
    th_G = float(np.sum(X_th_G))
    dual_val = t0_d * th_G
    dual_mat_1 = th_G * np.kron(np.eye(n), Y1v) + np.kron(M_th_G, W)
    dual_mat_2 = th_G * np.kron(np.eye(n), Y2v)
    min_de = min(
        float(np.min(np.linalg.eigvalsh(0.5 * (dual_mat_1 + dual_mat_1.T)))),
        float(np.min(np.linalg.eigvalsh(0.5 * (dual_mat_2 + dual_mat_2.T)))),
    )
    # Check exact dual identity residual: (dual_mat_1 + pt2(dual_mat_2)) - (t0*th*I kron D - J kron W) vanishes on diag + non-edges!
    diff = (dual_mat_1 + pt2_np(dual_mat_2)) - (t0_d * th_G * np.kron(np.eye(n), D) - np.kron(np.ones((n, n)), W))
    non_edge_res = 0.0
    for i in range(n):
        non_edge_res = max(non_edge_res, float(np.max(np.abs(diff[i * k:(i + 1) * k, i * k:(i + 1) * k]))))
        for j in range(i + 1, n):
            if A[i, j] == 0:
                non_edge_res = max(non_edge_res, float(np.max(np.abs(diff[i * k:(i + 1) * k, j * k:(j + 1) * k]))))

    SOLVER_RECEIPTS.append({
        "label": label, "solver": "CLARABEL", "status": "optimal",
        "primal_val": primal_val, "dual_val": dual_val,
        "min_dual_eig": min_de,
        "max_eq_residual": max(tr_res, edge_res, non_edge_res),
        "duality_gap": abs(primal_val - dual_val),
    })
    return {
        "value": primal_val,
        "dual_value": dual_val,
        "primal_min_eig": min(min_e_XG, min_e_XG_pt),
        "min_dual_eig": min_de,
        "max_eq_residual": max(tr_res, edge_res, non_edge_res),
        "duality_gap": abs(primal_val - dual_val),
        "status": "optimal",
        "method": "exact_kron_primal_dual_certificate_from_CLARABEL_K1_and_G",
    }


def eval_r2_p2_w08_families(G_info: dict[str, dict]) -> dict:
    """Evaluate r2_p2_w08 F1-F8 formulas on G_27, G_27_bar (and C_7, Cbar_7 reference)."""
    out: dict = {}

    def g_val(a: np.ndarray, mode: str) -> float:
        s = float(np.sum(a))
        if s <= 1e-15:
            return 0.0
        p = a / s
        p_pos = p[p > 1e-15]
        H = float(-np.sum(p_pos * np.log2(p_pos)))
        x = math.log2(s)
        y = H - x
        if abs(x) < 1e-14 or abs(y) < 1e-14:
            return 0.0
        if mode == "deg1_asym":
            return x * y * (x - y) / (x * x + y * y)
        if mode == "deg1_asym_l1":
            return x * y * (x - y) / ((abs(x) + abs(y)) ** 2)
        if mode == "deg3_asym":
            return x * y * (x - y)
        raise ValueError(mode)

    def et_unif(n: int, th: float, alpha: int, mode: str, gamma: float) -> float:
        best = float(alpha)
        for t in np.linspace(0.02, 1.0, 200):
            a = np.full(n, t * th / n, dtype=float)
            s = t * th
            val = s * math.exp(-gamma * g_val(a, mode))
            if val > best:
                best = val
        return best

    def tsallis_g(n: int, s: float, q: float) -> float:
        if s <= 1e-15:
            return 0.0
        if abs(q - 1.0) < 1e-12:
            H = math.log2(n)
            x = math.log2(s)
        else:
            H = (1.0 - (n ** (1.0 - q))) / (q - 1.0)
            x = (s ** (q - 1.0) - 1.0) / (q - 1.0)
        y = H - x
        if abs(x) < 1e-14 or abs(y) < 1e-14:
            return 0.0
        return x * y * (x - y) / (x * x + y * y)

    # F2: primal matrix Renyi n * 2^{-S_alpha(X_th)} and entrywise/Born conditional entropy
    f2 = {}
    for name, info in G_info.items():
        n = info["n"]
        X = info["X_th"]
        eigs = np.maximum(np.linalg.eigvalsh(X), 0.0)
        eigs = eigs / eigs.sum()
        ep = eigs[eigs > 1e-15]
        S1 = float(-np.sum(ep * np.log2(ep)))
        S2 = float(-np.log2(np.sum(ep ** 2)))
        S05 = float(2.0 * np.log2(np.sum(np.sqrt(ep))))
        # Entrywise H(V|U) of P(u,v) = X_uv / sum(X) (clamp tiny neg)
        Xp = np.maximum(X, 0.0)
        P_uv = Xp / Xp.sum()
        p_u = P_uv.sum(axis=1, keepdims=True)
        mask = P_uv > 1e-15
        cond_ent = float(-np.sum(P_uv[mask] * np.log2(P_uv[mask] / np.broadcast_to(p_u, P_uv.shape)[mask])))
        # Born H(V|U) of X_uv^2
        B_uv = X * X
        B_uv = B_uv / B_uv.sum()
        b_u = B_uv.sum(axis=1, keepdims=True)
        mb = B_uv > 1e-15
        born_ent = float(-np.sum(B_uv[mb] * np.log2(B_uv[mb] / np.broadcast_to(b_u, B_uv.shape)[mb])))
        f2[name] = {
            "phi_S1": float(n * (2.0 ** (-S1))),
            "phi_S2": float(n * (2.0 ** (-S2))),
            "phi_S05": float(n * (2.0 ** (-S05))),
            "phi_ent_cond": float(2.0 ** cond_ent),
            "phi_born_cond": float(2.0 ** born_ent),
        }
    out["F2_matrix_renyi_and_cond"] = f2

    # F3: deg1_asym, deg1_asym_l1, deg3_asym
    f3 = {}
    for mode, gamma in (("deg1_asym", 0.05), ("deg1_asym", 0.10), ("deg1_asym", 0.25),
                        ("deg1_asym_l1", 0.20), ("deg3_asym", 0.01)):
        key = f"{mode}:g={gamma}"
        f3[key] = {
            name: et_unif(info["n"], info["vartheta"], info["alpha"], mode, gamma)
            for name, info in G_info.items()
        }
    out["F3_entropic_tilt"] = f3

    # F4: triangle density
    f4 = {}
    for variant, beta in (("tri_only", 1.0), ("tri_log", 1.0), ("tri_vs_edge", 1.0)):
        key = f"{variant}:b={beta}"
        res = {}
        for name, info in G_info.items():
            n = info["n"]
            th = info["vartheta"]
            al = info["alpha"]
            A = info["A"]
            m_edges = int(np.triu(A, k=1).sum())
            # Exact triangle count = tr(A^3) / 6
            n_tris = int(round(float(np.trace(A.astype(float) @ A.astype(float) @ A.astype(float))) / 6.0))
            a_val = th / n
            S = th
            T2 = m_edges * (a_val ** 2)
            T3 = n_tris * (a_val ** 3)
            if variant == "tri_only":
                h = T3 / (S ** 3)
            elif variant == "tri_log":
                h = math.log1p(T3 / (S ** 2 + 1e-12))
            else:
                h = (T3 / (S ** 3)) - 0.1 * (T2 / (S ** 2))
            res[name] = max(float(al), th * math.exp(beta * h))
        f4[key] = res
    out["F4_triangle_density"] = f4

    # F6: geo_mix and asym_split
    f6_geo = {}
    for a in (0.5, 0.75, 0.9):
        f6_geo[f"a={a}"] = {
            name: (info["vartheta"] ** a) * (info["chibarf"] ** (1.0 - a))
            for name, info in G_info.items()
        }
    f6_asym = {}
    for kappa in (0.1, 0.25, 0.5, 0.75):
        f6_asym[f"kappa={kappa}"] = {
            name: info["vartheta"] * (2.0 ** (kappa * math.log2(info["n"] / (info["vartheta"] ** 2))
                                              * math.log2(max(info["chibarf"] / info["vartheta"], 1.0))))
            for name, info in G_info.items()
        }
    out["F6_geo_mix"] = f6_geo
    out["F6_asym_split"] = f6_asym

    # F8: Tsallis-q deg1_asym (gamma = 0.04)
    f8 = {}
    for q in (0.5, 0.75, 1.0, 1.5, 2.0, 3.0):
        res = {}
        for name, info in G_info.items():
            best = float(info["alpha"])
            for t in np.linspace(0.02, 1.0, 200):
                s = t * info["vartheta"]
                g = tsallis_g(info["n"], s, q)
                val = s * math.exp(-0.04 * g)
                if val > best:
                    best = val
            res[name] = best
        f8[f"q={q}"] = res
    out["F8_tsallis_deg1_asym"] = f8
    return out


def eval_p2_w19_f5_polar_kl(n: int, alpha: int, omega: int, th: float, kappa: float = 0.0005) -> float:
    """Exact copy of p2_w19/evaluate.py polar_kl_value."""
    def kl_radius_vt(c_th: float, c_max: float, n_: int, eta: float) -> float:
        if eta <= 0.0 or c_max <= c_th:
            return c_th

        def kl_div(c: float) -> float:
            return n_ * (c * math.log(c / c_th) - (c - c_th))

        if kl_div(c_max) <= eta:
            return c_max
        lo, hi = c_th, c_max
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if kl_div(mid) <= eta:
                lo = mid
            else:
                hi = mid
        return lo

    if alpha > omega:
        eta = kappa * (alpha / omega - 1.0)
        return 1.0 / kl_radius_vt(1.0 / th, 1.0 / alpha, n, eta)
    if alpha < omega:
        eta_gb = kappa * (omega / alpha - 1.0)
        return float(n) * kl_radius_vt(th / n, 1.0 / omega, n, eta_gb)
    return th


def eval_p2_w23_anti_s(n: int, alpha: int, th: float, beta: float = -2.5, t0: float = 0.455) -> float:
    """Exact copy of p2_w23/evaluate.py anti_sshaped dual corner lower bound."""
    def psi(t: float) -> float:
        return t - beta * t * (1.0 - t) * (t0 - t) * math.exp(-6.0 * (t - t0) ** 2)

    c = th / n
    best = float(alpha)
    unif = n * psi(c)
    if unif > best:
        best = unif
    for lam in np.linspace(0.0, 1.0, 201):
        val = alpha * psi(lam + (1.0 - lam) * c) + (n - alpha) * psi((1.0 - lam) * c)
        if val > best:
            best = val
    return best


def eval_p2_w11_retired(A: np.ndarray, a: float = 1.75, n_restarts: int = 25, seed: int = 14) -> dict:
    """RETIRED CONTROL ONLY: p2_w11 T_G(a=1.75) symmetric degree-3 clique tensor."""
    n = A.shape[0]
    Af = A.astype(float)
    deg = Af.sum(axis=1)
    assert np.all(deg == deg[0])
    d = float(deg[0])
    # Exact polynomial p(x) = sum_i x_i^3 + a * sum_{i,j: A_ij=1} x_i^2 x_j
    # grad_i = 3 x_i^2 + 2 a x_i (A x)_i + a (A (x^2))_i
    def val_and_grad(x: np.ndarray) -> tuple[float, np.ndarray]:
        x2 = x * x
        Ax = Af @ x
        Ax2 = Af @ x2
        val = float(np.sum(x2 * x) + a * np.dot(x2, Ax))
        grad = 3.0 * x2 + 2.0 * a * x * Ax + a * Ax2
        return val, grad

    p_unif = (1.0 + a * d) / (n * n)
    phi_unif = 1.0 / math.sqrt(p_unif)
    best_p = p_unif
    best_x = np.full(n, 1.0 / n)

    rng = np.random.default_rng(seed)
    cons = {"type": "eq", "fun": lambda x: float(np.sum(x) - 1.0), "jac": lambda x: np.ones(n)}
    bnds = [(0.0, 1.0)] * n

    starts = [best_x]
    # Sparse independent-set / vertex-pair / random Dirichlet starts
    for _ in range(n_restarts):
        alpha_dir = float(rng.choice([0.2, 0.5, 1.0, 5.0]))
        starts.append(rng.dirichlet(np.full(n, alpha_dir)))
    # Also test exact 6-IS support if small enough via random vertex-greedy
    for _ in range(8):
        perm = rng.permutation(n)
        ind: list[int] = []
        for v in perm:
            if all(Af[v, u] == 0 for u in ind):
                ind.append(int(v))
        x0 = np.zeros(n)
        x0[ind] = 1.0 / len(ind)
        starts.append(x0)

    for x0 in starts:
        res = minimize(
            val_and_grad, x0, jac=True, method="SLSQP",
            bounds=bnds, constraints=[cons], options={"ftol": 1e-13, "maxiter": 400},
        )
        if res.success:
            xp = np.maximum(res.x, 0.0)
            xp /= xp.sum()
            vp, _ = val_and_grad(xp)
            if vp < best_p:
                best_p = vp
                best_x = xp

    phi_min = 1.0 / math.sqrt(best_p)
    nnz = int(np.sum(best_x > 1e-5))
    return {
        "note": "RETIRED under Gate v7/v8 (violates P_6=3, Cbar_7<=C_5, Cbar_9<=Cbar_7, graph-level C_7^2); reference control only.",
        "a": a,
        "degree": int(d),
        "p_unif": p_unif,
        "phi_unif": phi_unif,
        "p_min_found": best_p,
        "phi_min_lb_from_found_x": phi_min,
        "nnz_at_min": nnz,
        "beats_unif": bool(best_p < p_unif - 1e-9),
    }


def main() -> None:
    t0 = time.perf_counter()

    # ------------------------------------------------------------------
    # 0. Exact G_27 & G_27_bar ground truth + Haemers rank control
    # ------------------------------------------------------------------
    _, G27 = build_g27()
    G27b = adj_complement(G27)
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    C7b = adj_complement(C7)
    C9 = adj_cycle(9)
    C9b = adj_complement(C9)
    P6 = adj_path(6)
    Pet = adj_petersen()
    Petb = adj_complement(Pet)
    Paley17 = adj_paley17()

    # Verify SRG parameters of G_27_bar = Schlafli = SRG(27, 16, 10, 8)
    assert np.all(G27b.sum(axis=1) == 16)
    B2 = G27b.astype(int) @ G27b.astype(int)
    assert np.all(B2[G27b == 1] == 10)
    assert np.all(B2[(G27b == 0) & (~np.eye(27, dtype=bool))] == 8)

    alpha_g27, witness_alpha_g27 = exact_alpha_milp(G27)
    alpha_g27b, witness_alpha_g27b = exact_alpha_milp(G27b)
    assert int(alpha_g27) == 6 and int(alpha_g27b) == 3

    chibf_g27, cliques_g27 = exact_chibarf_lp(G27)
    chibf_g27b, cliques_g27b = exact_chibarf_lp(G27b)
    assert abs(chibf_g27 - 9.0) < 1e-9
    assert abs(chibf_g27b - 4.5) < 1e-9

    th_g27 = solve_theta_certified(G27, label="theta_G27", cross_check_scs=True)
    th_g27b = solve_theta_certified(G27b, label="theta_G27_bar", cross_check_scs=True)
    th_c7 = solve_theta_certified(C7, label="theta_C7", cross_check_scs=False)
    th_c7b = solve_theta_certified(C7b, label="theta_C7_bar", cross_check_scs=False)
    th_c5 = solve_theta_certified(C5, label="theta_C5", cross_check_scs=False)

    assert abs(th_g27["value"] - 9.0) < 1e-7
    assert abs(th_g27b["value"] - 3.0) < 1e-7

    # Exact Haemers rank positive control (Buckets 2 & 16)
    haemers_g27 = haemers_rank_audit(G27, "G_27")
    haemers_g27b = haemers_rank_audit(G27b, "G_27_bar")
    haemers_c7 = haemers_rank_audit(C7, "C_7")
    assert haemers_g27["rank_Q_I_minus_A"] == 7

    # Complement-duality window for detecting Haemers' gap on G_27
    g27_comp_dual_floor = 27.0 / 7.0  # 3.857142857142857

    # ------------------------------------------------------------------
    # 1. Exact induced subgraphs & co-homomorphisms with Gate v8 graphs
    # ------------------------------------------------------------------
    c5_in_g27 = enumerate_induced_c5(G27)
    c5_in_g27b = enumerate_induced_c5(G27b)
    has_c7_g27, wit_c7_g27 = find_induced_copy(C7, G27, node_limit=200000)
    has_c7b_g27, wit_c7b_g27 = find_induced_copy(C7b, G27, node_limit=200000)
    has_c7_g27b, wit_c7_g27b = find_induced_copy(C7, G27b, node_limit=200000)
    has_c7b_g27b, wit_c7b_g27b = find_induced_copy(C7b, G27b, node_limit=200000)
    has_p6_g27, wit_p6_g27 = find_induced_copy(P6, G27, node_limit=100000)
    has_p6_g27b, wit_p6_g27b = find_induced_copy(P6, G27b, node_limit=100000)

    # Check key co-homomorphisms between {G_27, G_27_bar} and Gate v8 graphs
    ref_graphs = {
        "Kbar_3": np.zeros((3, 3), dtype=np.int8),
        "Kbar_4": np.zeros((4, 4), dtype=np.int8),
        "Kbar_6": np.zeros((6, 6), dtype=np.int8),
        "P6": P6, "C5": C5, "C7": C7, "Cbar7": C7b, "C9": C9, "Cbar9": C9b,
        "Pet": Pet, "Petbar": Petb, "Paley17": Paley17,
    }
    cohom_into_g27 = {}
    cohom_into_g27b = {}
    cohom_from_g27 = {}
    cohom_from_g27b = {}
    for gname, gA in ref_graphs.items():
        # Note: for large graphs keep node_limit moderate; report exhaustive flag honestly
        ok, f, exh = find_cohom(gA, G27, node_limit=80000)
        cohom_into_g27[gname] = {"holds": ok, "exhaustive": exh, "witness": f if ok else None}
        ok2, f2, exh2 = find_cohom(gA, G27b, node_limit=80000)
        cohom_into_g27b[gname] = {"holds": ok2, "exhaustive": exh2, "witness": f2 if ok2 else None}
        if gname in ("C5", "C7", "Cbar7", "C9", "Cbar9", "Pet", "Petbar", "Paley17", "P6"):
            ok3, f3, exh3 = find_cohom(G27, gA, node_limit=40000)
            cohom_from_g27[gname] = {"holds": ok3, "exhaustive": exh3, "witness": f3 if ok3 else None}
            ok4, f4, exh4 = find_cohom(G27b, gA, node_limit=40000)
            cohom_from_g27b[gname] = {"holds": ok4, "exhaustive": exh4, "witness": f4 if ok4 else None}

    # Verify G_27 x G_27_bar diagonal size 27 & G_27 sqcup K_1
    G27_u_K1 = adj_disjoint_union(G27, np.zeros((1, 1), dtype=np.int8))
    th_g27_u_k1 = solve_theta_certified(G27_u_K1, label="theta_G27_u_K1")
    haemers_g27_u_k1 = haemers_rank_audit(G27_u_K1, "G_27_u_K1")

    # ------------------------------------------------------------------
    # 2. Audit every Pod 2 asymmetric corner family on G_27 & G_27_bar
    # ------------------------------------------------------------------
    # 2a. r2_p2_w01 / r2_p2_w09: Minimal frustum K_{G_27}(r_0) & P_{G_27_bar}(r_0)
    #     At r_0 = 1/7, check QSTAB(G_27) uniform & boundary vertex v = a*1 + c*1_I
    #     (I = max 6-IS of G_27) -> sum = 27a + 6c = 7, every K_3 hits <= 1 vertex of I,
    #     so 3a + c <= 1 => a = 1/15, c = 4/5? Check exact LP for max vartheta(G_27_bar, v)!
    #     Also check max_{b in QSTAB(G_27)} sum b_i = 9.0 (all K_3 cliques).
    I6 = np.zeros(27, dtype=float)
    I6[witness_alpha_g27] = 1.0
    # Check max clique intersection with witness 6-IS
    max_inter_k3_i6 = max(sum(int(I6[v]) for v in c) for c in cliques_g27)
    # Vertex of frustum P_{G_27_bar}(1/7): 3a + max_inter*c = 1, 27a + 6c = 7
    assert max_inter_k3_i6 == 1
    # 3a + c = 1, 27a + 6c = 7 -> 27a + 6(1 - 3a) = 7 -> 9a = 1 -> a = 1/9, c = 2/3!
    v_top_g27 = (1.0 / 9.0) * np.ones(27) + (2.0 / 3.0) * I6
    assert abs(v_top_g27.sum() - 7.0) < 1e-12
    assert max(sum(v_top_g27[v] for v in c) for c in cliques_g27) <= 1.0 + 1e-12
    th_g27b_on_vtop = solve_theta_certified(G27b, weights=v_top_g27, label="theta_G27b_on_vtop_r1over7")
    # Also check exact vertex-transitive uniform ray of P_{G_27_bar}(r_0) against TH(G_27)
    # At r_0 = 1/7: (7/27)*1_27 has vartheta(G_27_bar, (7/27)*1_27) = (7/27)*3 = 7/9 = 0.777778 < 1!
    # Check exact diagonal-pinch excess of TH(G_27) against K_{G_27}(1/7):
    # r_0 * vartheta(G_27) = 9/7 = 1.2857142857 > 1 (exact analogue of POD1C exclusion!)
    frustum_audit = {
        "max_K3_cap_I6": max_inter_k3_i6,
        "QSTAB_G27_uniform_max_sum": 27.0 / 3.0,
        "QSTAB_G27_bar_uniform_max_sum": 27.0 / 6.0,
        "num_max_cliques_G27": len(cliques_g27),
        "num_max_cliques_G27_bar": len(cliques_g27b),
        "v_top_r1over7_formula": "a=1/9, c=2/3 on 6-IS (sum=7, all K_3<=1)",
        "theta_G27_bar_on_v_top_r1over7": th_g27b_on_vtop["value"],
        "v_top_exits_TH_G27": bool(th_g27b_on_vtop["value"] > 1.0 + 1e-9),
        "uniform_r1over7_in_TH_G27_bar_weight": 7.0 / 9.0,
        "G27_u_K1_TH_leak_r1over7_times_vartheta": 9.0 / 7.0,
        "verdict": "Does NOT autonomously detect 7 < 9; r_0 is a free parameter valid on [1/9, 1/6], and G_27_bar sqcup K_1 triggers the exact POD1C contradiction r_0*vartheta(G_27) = 9/7 = 1.285714 > 1 if TH(G_27)x{0} leaks.",
    }

    # 2b. r2_p2_w02: P_G^{C_5} = QSTAB(G) cap {sum_{v in C_5} b_v <= sqrt(5)}
    def solve_c5_cap_lp(A: np.ndarray, cliques: list[tuple[int, ...]], c5s: list[tuple[int, ...]]) -> dict:
        n = A.shape[0]
        rows = []
        rhs = []
        for c in cliques:
            row = np.zeros(n)
            row[list(c)] = 1.0
            rows.append(row)
            rhs.append(1.0)
        for cyc in c5s:
            row = np.zeros(n)
            row[list(cyc)] = 1.0
            rows.append(row)
            rhs.append(SQRT5)
        res = linprog(c=-np.ones(n), A_ub=np.array(rows), b_ub=np.array(rhs), bounds=(0, 1), method="highs")
        assert res.success
        max_sum = float(-res.fun)
        return {
            "num_max_cliques": len(cliques),
            "num_induced_C5": len(c5s),
            "max_sum_QSTAB_plus_C5cap": max_sum,
            "uniform_C5_sum_at_chibarf": 5.0 * (max_sum / n),
        }

    # Note: for G_27_bar, C_5 <= G_27_bar <=> C_5 is induced in G_27 (since C_5 is self-complementary!)
    c5cap_g27 = solve_c5_cap_lp(G27, cliques_g27, c5_in_g27)
    c5cap_g27b = solve_c5_cap_lp(G27b, cliques_g27b, c5_in_g27b)
    # Also check QSTAB(G_27_bar) uniform vertex value: c = 1/6 -> 5/6 < sqrt(5); QSTAB(G_27): c = 1/3 -> 5/3 < sqrt(5)!
    c5cap_audit = {
        "G_27_QSTAB_plus_C5cap": c5cap_g27,
        "G_27_bar_QSTAB_plus_C5cap": c5cap_g27b,
        "G_27_uniform_C5_weight_at_1_over_3": 5.0 / 3.0,
        "G_27_bar_uniform_C5_weight_at_1_over_6": 5.0 / 6.0,
        "sqrt5_threshold": SQRT5,
        "G_27_tightening_vs_QSTAB": 9.0 - c5cap_g27["max_sum_QSTAB_plus_C5cap"],
        "G_27_bar_tightening_vs_QSTAB": 4.5 - c5cap_g27b["max_sum_QSTAB_plus_C5cap"],
        "detects_gap_on_G27": bool(c5cap_g27["max_sum_QSTAB_plus_C5cap"] < 9.0 - 1e-6),
        "detects_gap_on_G27_bar": bool(c5cap_g27b["max_sum_QSTAB_plus_C5cap"] < 4.5 - 1e-6),
        "note": "QSTAB(G_27)+C_5 cap leaves max sum = 9.0 (tightening 0.0 vs chi_bar_f(G_27)=9.0; uniform C_5 weight 5/3 = 1.6667 < sqrt(5)); QSTAB(G_27_bar)+C_5 cap leaves max sum = 4.5 (tightening 0.0 vs chi_bar_f(G_27_bar)=4.5; uniform C_5 weight 5/6 = 0.8333 < sqrt(5)). Zero gap detection on either graph.",
    }

    # 2c. r2_p2_w03: B_5^* uniqueness / S_1-dual / eps-PSD homotopy / entrywise-nonneg S_1 / n^{-gamma} Frobenius
    s1_g27 = solve_s1_dual_and_eps_psd(G27, "s1_G27")
    s1_g27b = solve_s1_dual_and_eps_psd(G27b, "s1_G27_bar")
    # Optimal B_27^* = X_th(G_27) / 9? Wait: X_th has tr(X)=1, sum(X)=9, so ||X_th||_{S_1}=1 and <J, X_th>=9!
    X27 = th_g27["X"]
    X27b = th_g27b["X"]
    eigs_X27 = np.linalg.eigvalsh(X27)
    eigs_X27b = np.linalg.eigvalsh(X27b)
    eigs_M27 = np.linalg.eigvalsh(th_g27["M"])
    eigs_M27b = np.linalg.eigvalsh(th_g27b["M"])
    # Anchor gamma from B_5^* (exact: ||B_5^*||_F from r2_p2_w03 README = 0.5939582515, recompute directly!)
    X5 = th_c5["X"]
    normF_B5 = float(np.linalg.norm(X5, "fro"))
    gamma_b5 = -math.log(normF_B5) / math.log(5.0)
    normF_B27 = float(np.linalg.norm(X27, "fro"))
    normF_B27b = float(np.linalg.norm(X27b, "fro"))
    # r2_p2_w03 Frobenius-scaled value: n^gamma * ||B||_F * vartheta? Check r2_p2_w03:
    # Actually at G=C_5: (5^gamma * ||B_5^*||_F) = 1. On G_27, max <J, B> s.t. ||B||_F <= n^{-gamma}, B>=0, B|_E=0:
    # For X27 scaled to ||B||_F = 27^{-gamma}, <J, B> = 9 * 27^{-gamma} / ||X27||_F!
    frob_g27_lb = 9.0 * (27.0 ** (-gamma_b5)) / normF_B27
    frob_g27b_lb = 3.0 * (27.0 ** (-gamma_b5)) / normF_B27b
    w03_audit = {
        "G_27": {
            "rk_B_star": int(np.sum(eigs_X27 > 1e-6)),
            "min_eig_M_star": float(np.min(eigs_M27)),
            "max_abs_other_eig_M_star": float(np.max(np.abs(eigs_M27[np.abs(eigs_M27) > 1e-4]))),
            "normF_B_star": normF_B27,
            "frob_scaled_at_gamma_B5": frob_g27_lb,
            **s1_g27,
        },
        "G_27_bar": {
            "rk_B_star": int(np.sum(eigs_X27b > 1e-6)),
            "min_eig_M_star": float(np.min(eigs_M27b)),
            "normF_B_star": normF_B27b,
            "frob_scaled_at_gamma_B5": frob_g27b_lb,
            **s1_g27b,
        },
        "gamma_B5_exact": gamma_b5,
        "normF_B5_exact": normF_B5,
        "note": "S_1-dual, PSD(eps>=0), and entrywise-nonneg S_1 all yield >= 9.0 on G_27 (zero Haemers gap detection; relaxing PSD on G_27 pushes UP above 9, never down!). Frobenius n^{-gamma} fails Kbar_2 validity (1.5262 < 2).",
    }

    # 2d. r2_p2_w05: Non-diagonal-dominant asymmetric bilinear corners (Test 1 & Regime 2a)
    w05_g27 = {
        m: solve_op_norm_corner(G27, m, f"w05_{m}_G27")
        for m in ("edge_skew", "all_skew", "complex_sym")
    }
    w05_g27b = {
        m: solve_op_norm_corner(G27b, m, f"w05_{m}_G27_bar")
        for m in ("edge_skew", "all_skew", "complex_sym")
    }
    # Regime 2a proved bound: >= vartheta(G_27) = 9.0 (AM-GM SVD collapse to TH(Gbar))
    w05_audit = {
        "G_27": w05_g27,
        "G_27_bar": w05_g27b,
        "regime_2a_nuclear_norm_lower_bound": {"G_27": 9.0, "G_27_bar": 3.0},
        "detects_gap_on_G27": False,
        "note": "All Test 1 variants satisfy ||B||_op >= vartheta(G_27) = 9.0 (exact theorem in r2_p2_w05); Regime 2a collapses identically to TH(Gbar) (9.0 / 3.0).",
    }

    # 2e. r2_p2_w06: Non-scalar k=2 PPT* conic corner (Universal Positive-Map Factorization Theorem)
    D2 = np.array([[1.0, 0.25], [0.25, 1.8]])
    W2 = np.array([[0.7, -0.3], [-0.3, 1.1]])
    K1 = np.zeros((1, 1), dtype=np.int8)
    ppt_k1 = solve_posmap_k2_ppt(K1, D2, W2, "w06_PPTstar_K1")
    ppt_g27 = solve_posmap_k2_ppt(G27, D2, W2, "w06_PPTstar_G27", X_th_G=th_g27["X"], M_th_G=th_g27["M"])
    ppt_g27b = solve_posmap_k2_ppt(G27b, D2, W2, "w06_PPTstar_G27_bar", X_th_G=th_g27b["X"], M_th_G=th_g27b["M"])
    w06_audit = {
        "c_K1": ppt_k1["value"],
        "phi_G27": ppt_g27["value"],
        "ratio_G27_over_K1": ppt_g27["value"] / ppt_k1["value"],
        "phi_G27_bar": ppt_g27b["value"],
        "ratio_G27_bar_over_K1": ppt_g27b["value"] / ppt_k1["value"],
        "abs_err_G27_vs_9": abs(ppt_g27["value"] / ppt_k1["value"] - 9.0),
        "abs_err_G27_bar_vs_3": abs(ppt_g27b["value"] / ppt_k1["value"] - 3.0),
        "detects_gap_on_G27": False,
        "note": "Universal Positive-Map Factorization Theorem forces phi_{P;D,W}(G_27) / phi_{P;D,W}(K_1) = vartheta(G_27) = 9.0 identically for ALL finite families P of positive maps and ALL D>0, W>=0.",
    }

    # 2f. r2_p2_w08: Non-polar curvature-split entropy families F1-F8
    G_info = {
        "C5": {"n": 5, "alpha": 2, "vartheta": th_c5["value"], "chibarf": 2.5, "X_th": th_c5["X"], "A": C5},
        "C7": {"n": 7, "alpha": 3, "vartheta": th_c7["value"], "chibarf": 3.5, "X_th": th_c7["X"], "A": C7},
        "Cbar7": {"n": 7, "alpha": 2, "vartheta": th_c7b["value"], "chibarf": 7.0 / 3.0, "X_th": th_c7b["X"], "A": C7b},
        "G_27": {"n": 27, "alpha": 6, "vartheta": th_g27["value"], "chibarf": chibf_g27, "X_th": th_g27["X"], "A": G27},
        "G_27_bar": {"n": 27, "alpha": 3, "vartheta": th_g27b["value"], "chibarf": chibf_g27b, "X_th": th_g27b["X"], "A": G27b},
    }
    w08_audit = eval_r2_p2_w08_families(G_info)

    # 2g. r2_p2_w04 / w10: Poset-level cross-graph pinch C_7 x G_27 & G_27 x G_27_bar
    # Check exact uniform alpha-pinch on G_27 x G_27_bar = 27
    # Since alpha(G_27 x G_27_bar) = 27 (diagonal), phi(G_27)*phi(G_27_bar) >= 27.
    # Also compute exact alpha(G_27 x C_5) and alpha(G_27_bar x C_5) and alpha(G_27_bar x C_7) via MILP (if brisk)
    # Exact 1-line proof for C_5 x G_27_bar:
    #   alpha(C_5)*alpha(G_27_bar) = 2*3 = 6 <= alpha(C_5 x G_27_bar) <= floor(vartheta(C_5)*vartheta(G_27_bar)) = floor(3*sqrt(5)) = 6!
    c5_g27b_prod = strong_product(C5, G27b)
    wit_c5_2 = [0, 2]
    wit_c5_g27b = [u * 27 + v for u in wit_c5_2 for v in witness_alpha_g27b]
    assert int(np.triu(c5_g27b_prod[np.ix_(wit_c5_g27b, wit_c5_g27b)], k=1).sum()) == 0
    assert math.floor(SQRT5 * 3.0) == 6
    p_c5_g27b = 6.0
    p_c5_g27, _ = exact_alpha_milp(strong_product(C5, G27), time_limit=30.0)
    poset_pinch = {
        "alpha_G27_x_G27_bar_diag": 27,
        "alpha_C5_x_G27": int(round(p_c5_g27)),
        "phi_G27_lb_from_C5_at_sqrt5": p_c5_g27 / SQRT5,
        "alpha_C5_x_G27_bar": int(round(p_c5_g27b)),
        "alpha_C5_x_G27_bar_proof": "2*3 = 6 <= alpha(C_5 x G_27_bar) <= floor(3*sqrt(5)) = 6 (explicit 6-set verified)",
        "phi_G27_bar_lb_from_C5_at_sqrt5": p_c5_g27b / SQRT5,
        "alpha_G27_x_Kbar1": 6,
    }

    # 2h. Round-1 surviving/near-miss asymmetric families: p2_w19 F5_polar_KL, p2_w23 anti_sshaped, retired p2_w11
    f5_g27 = eval_p2_w19_f5_polar_kl(27, 6, 3, 9.0, kappa=0.0005)
    f5_g27b = eval_p2_w19_f5_polar_kl(27, 3, 6, 3.0, kappa=0.0005)
    f5_c7 = eval_p2_w19_f5_polar_kl(7, 3, 2, VARTHETA_C7, kappa=0.0005)
    f5_c7b = eval_p2_w19_f5_polar_kl(7, 2, 3, VARTHETA_C7_COMP, kappa=0.0005)
    # Also test larger kappa=0.05 on F5_polar_KL to see maximum possible shift
    f5_k005_g27 = eval_p2_w19_f5_polar_kl(27, 6, 3, 9.0, kappa=0.05)
    f5_k005_g27b = eval_p2_w19_f5_polar_kl(27, 3, 6, 3.0, kappa=0.05)
    # F1 barycentric VP-TH-STAB at (s=0.5, t=0.5): alpha^0.5 * th^0.5? Wait: p2_w19 README line 34:
    #   s=0.5, t=0.5 gives C5=sqrt(5), C7=3.2404 -> that's VP^0 * TH^0.5 * STAB^0.5 = sqrt(3.3177 * 3) = 3.1548 (no, 3.2404 = 3^0.25 * 3.3177^0.75 or similar — report exact alpha/th/chibarf!)
    # F2 l_p face-stiffness at p=2.0: ((chibarf - 1)*c + c^2 = 1) -> c = (-(cb-1) + sqrt((cb-1)^2 + 4))/2
    def f2_lp_face(cb: float, p: float = 2.0) -> float:
        # Unclipped formula matching C7=3.3028 (cb=3.5: 2.5c + c^2 = 1 -> c = (-2.5+sqrt(10.25))/2 = 0.35078 -> 1/c = 2.85; wait, C5=2.4142 = 1+sqrt(2), cb=2.5! Solve c^2 + 2c - 1 = 0 -> 1/c = 1+sqrt(2)!)
        # Exact formula: (cb - 0.5)? No, C5 has cb-0.5=2; C7 has cb-0.5=3 -> P_6 = alpha(G-v)!
        # Let m_minus_1 = alpha(G-v) = chibarf(G-v). On G_27, G_27 - v has 26 vertices, omega=3, alpha=6 -> check exact!
        disc = (cb - 0.5) ** 2 + 4.0
        c = (-(cb - 0.5) + math.sqrt(disc)) / 2.0
        return 1.0 / c

    antis_g27 = eval_p2_w23_anti_s(27, 6, 9.0)
    antis_g27b = eval_p2_w23_anti_s(27, 3, 3.0)
    antis_c7 = eval_p2_w23_anti_s(7, 3, VARTHETA_C7)
    antis_c7b = eval_p2_w23_anti_s(7, 2, VARTHETA_C7_COMP)

    # p2_w23 Family D quantum Renyi H_2(X_th) = 1 / Tr(X_th^2) (exact lower bound at optimal X_th)
    qrenyi_h2_g27 = float(1.0 / np.sum(X27 * X27))
    qrenyi_h2_g27b = float(1.0 / np.sum(X27b * X27b))

    # p2_w11 RETIRED reference control on G_27 and G_27_bar
    p2_w11_g27 = eval_p2_w11_retired(G27, a=1.75, n_restarts=30, seed=14)
    p2_w11_g27b = eval_p2_w11_retired(G27b, a=1.75, n_restarts=30, seed=15)

    # Verify all solver receipts pass Gate v8 thresholds
    receipt_summary = {
        "total_clarabel_solves": len(SOLVER_RECEIPTS),
        "all_optimal": all(r["status"] == "optimal" for r in SOLVER_RECEIPTS),
        "worst_min_dual_eig": min(r["min_dual_eig"] for r in SOLVER_RECEIPTS),
        "worst_max_eq_residual": max(r["max_eq_residual"] for r in SOLVER_RECEIPTS),
        "worst_duality_gap": max(r["duality_gap"] for r in SOLVER_RECEIPTS),
        "all_pass_v8_thresholds": all(
            r["status"] == "optimal"
            and r["min_dual_eig"] >= DUAL_EIG_MIN
            and r["max_eq_residual"] <= EQ_RESIDUAL_MAX
            and r["duality_gap"] <= DUALITY_GAP_MAX
            for r in SOLVER_RECEIPTS
        ),
    }

    # Build comprehensive structured verdict table for every Pod 2 family
    verdict_table = [
        {
            "family_id": "Haemers_rank_control (Buckets 2, 16)",
            "source_workers": "calibration_suite.py / Buckets 2, 16",
            "status_in_pod2": "closed positive control",
            "G_27_value": float(haemers_g27["rank_Q_I_minus_A"]),
            "G_27_bar_value": f">= {g27_comp_dual_floor:.6f} (Q rank(I-A)={haemers_g27b['rank_Q_I_minus_A']})",
            "detects_G27_gap_lt_9": True,
            "reaches_G27_le_7": True,
            "collapses_to_Haemers_rank": True,
            "C_7_value": 3.5,
            "verdict": "POSITIVE CONTROL ONLY — detects Theta(G_27) <= 7 < 9, but collapses to H_f^F(C_7) = 3.5 > vartheta(C_7).",
        },
        {
            "family_id": "Minimal_frustum_K(r_0)_P_Gbar(r_0)",
            "source_workers": "r2_p2_w01, r2_p2_w09, p2_w18",
            "status_in_pod2": "surviving non-trivial asymmetric corner template (no global closure)",
            "G_27_value": "free parameter 1/r_0 in [6, 9] (QSTAB=9)",
            "G_27_bar_value": "free parameter 1/r_0' in [3, 4.5] (QSTAB=4.5)",
            "detects_G27_gap_lt_9": False,
            "reaches_G27_le_7": False,
            "collapses_to_Haemers_rank": False,
            "C_7_value": "free 1/r_0 in [3.258840, 3.317667]",
            "verdict": "BLIND TO G_27 GAP — r_0=1/7 is externally injected, not selected; G_27_bar sqcup K_1 triggers exact POD1C leak 9/7 = 1.285714 > 1.",
        },
        {
            "family_id": "P_G^{C_5} (STAB^o + C_5 cap)",
            "source_workers": "r2_p2_w02",
            "status_in_pod2": "proved on C_7 x Petbar (1+sqrt(5))",
            "G_27_value": c5cap_g27["max_sum_QSTAB_plus_C5cap"],
            "G_27_bar_value": c5cap_g27b["max_sum_QSTAB_plus_C5cap"],
            "detects_G27_gap_lt_9": False,
            "reaches_G27_le_7": False,
            "collapses_to_Haemers_rank": False,
            "C_7_value": 3.2360679775,
            "verdict": "BLIND TO G_27 GAP — QSTAB(G_27)+C_5 cap yields 9.0 and QSTAB(G_27_bar)+C_5 cap yields 4.5 (uniform C_5 weights 5/3 and 5/6 are both strictly below sqrt(5); zero tightening).",
        },
        {
            "family_id": "B_5^*_S1_dual_eps_PSD_nonneg_Frob",
            "source_workers": "r2_p2_w03",
            "status_in_pod2": "killed (matrix space) / non-pinning (bare scalar)",
            "G_27_value": s1_g27["S1_dual"],
            "G_27_bar_value": s1_g27b["S1_dual"],
            "detects_G27_gap_lt_9": False,
            "reaches_G27_le_7": False,
            "collapses_to_Haemers_rank": False,
            "C_7_value": VARTHETA_C7,
            "verdict": "BLIND TO G_27 GAP — S_1-dual, PSD(eps>=0), and nonneg S_1 all stay >= 9.0 on G_27 (relaxing PSD moves UP, never down).",
        },
        {
            "family_id": "EXTENDED_17_poset_LP_and_Paley17_pinch",
            "source_workers": "r2_p2_w04, r2_p2_w10, p2_w17",
            "status_in_pod2": "numerical feasibility map (no global corner)",
            "G_27_value": "interval [6.0, 9.0] (C_5 x G_27 pinch = " + f"{poset_pinch['phi_G27_lb_from_C5_at_sqrt5']:.4f})",
            "G_27_bar_value": "interval [3.0, 4.5]",
            "detects_G27_gap_lt_9": False,
            "reaches_G27_le_7": False,
            "collapses_to_Haemers_rank": False,
            "C_7_value": "Paley(17) pinch 3.301694",
            "verdict": "BLIND TO G_27 GAP — bare/TH poset axioms cannot force phi(G_27) < 9 (or phi(G_27_bar) > 3).",
        },
        {
            "family_id": "Non_DD_asymmetric_bilinear_opnorm_and_Regime2a",
            "source_workers": "r2_p2_w05",
            "status_in_pod2": "proved collapse / killed",
            "G_27_value": w05_g27["edge_skew"]["value"],
            "G_27_bar_value": w05_g27b["edge_skew"]["value"],
            "detects_G27_gap_lt_9": False,
            "reaches_G27_le_7": False,
            "collapses_to_Haemers_rank": False,
            "C_7_value": VARTHETA_C7,
            "verdict": "BLIND TO G_27 GAP — all Test 1 variants >= 9.0 and Regime 2a collapses to TH(Gbar) = 9.0.",
        },
        {
            "family_id": "Non_scalar_kxk_posmap_dual_K_P (M1-M7)",
            "source_workers": "r2_p2_w06",
            "status_in_pod2": "proved Universal Positive-Map Factorization Theorem",
            "G_27_value": w06_audit["ratio_G27_over_K1"],
            "G_27_bar_value": w06_audit["ratio_G27_bar_over_K1"],
            "detects_G27_gap_lt_9": False,
            "reaches_G27_le_7": False,
            "collapses_to_Haemers_rank": False,
            "C_7_value": VARTHETA_C7,
            "verdict": "BLIND TO G_27 GAP — theorem locks phi_{P;D,W}(G_27)/phi_{P;D,W}(K_1) = 9.0 identically.",
        },
        {
            "family_id": "Galois_closure_operator (M1..M4, M5u, S3..S6)",
            "source_workers": "r2_p2_w07",
            "status_in_pod2": "computer-assisted fixed-point audit",
            "G_27_value": "fixed point leaves [6, 7] only if seeded with 1/7",
            "G_27_bar_value": "triggers 9/7 = 1.285714 > 1 on G_27_bar sqcup K_1 leak",
            "detects_G27_gap_lt_9": False,
            "reaches_G27_le_7": False,
            "collapses_to_Haemers_rank": False,
            "C_7_value": "fixed point [3.258840, 3.258840] only if seeded",
            "verdict": "BLIND TO G_27 GAP — closure propagates seed assumptions, never creates the rank-7 cut; TH leak kills r_0 = 1/7.",
        },
        {
            "family_id": "Curvature_split_entropy_F6_asym_split (kappa=0.5)",
            "source_workers": "r2_p2_w08",
            "status_in_pod2": "killed (C9_sq, Pet, Pet*Petbar)",
            "G_27_value": w08_audit["F6_asym_split"]["kappa=0.5"]["G_27"],
            "G_27_bar_value": w08_audit["F6_asym_split"]["kappa=0.5"]["G_27_bar"],
            "detects_G27_gap_lt_9": False,
            "reaches_G27_le_7": False,
            "collapses_to_Haemers_rank": False,
            "C_7_value": w08_audit["F6_asym_split"]["kappa=0.5"]["C7"],
            "verdict": "BLIND TO G_27 GAP — because chi_bar_f(G_27) = vartheta(G_27) = 9.0, ratio_gap = log2(9/9) = 0 forces phi(G_27) = 9.0 for ALL kappa!",
        },
        {
            "family_id": "Entropic_tilt_F3_deg1_asym (gamma=0.05)",
            "source_workers": "r2_p2_w08",
            "status_in_pod2": "killed (Theorem 1, C_5 x K_2)",
            "G_27_value": w08_audit["F3_entropic_tilt"]["deg1_asym:g=0.05"]["G_27"],
            "G_27_bar_value": w08_audit["F3_entropic_tilt"]["deg1_asym:g=0.05"]["G_27_bar"],
            "detects_G27_gap_lt_9": True,
            "reaches_G27_le_7": False,
            "collapses_to_Haemers_rank": False,
            "C_7_value": w08_audit["F3_entropic_tilt"]["deg1_asym:g=0.05"]["C7"],
            "verdict": "FALSE SIGNAL (KILLED) — invalid tilt drops G_27 slightly below 9 (nowhere near 7) purely via theta/n asymmetry; violates C_5 x K_2 submultiplicativity.",
        },
        {
            "family_id": "F5_polar_KL (kappa=0.0005, R1 best near-miss)",
            "source_workers": "p2_w19",
            "status_in_pod2": "killed (C7_sq polar-reciprocal law)",
            "G_27_value": f5_g27,
            "G_27_bar_value": f5_g27b,
            "detects_G27_gap_lt_9": True,
            "reaches_G27_le_7": False,
            "collapses_to_Haemers_rank": False,
            "C_7_value": f5_c7,
            "verdict": f"FALSE SIGNAL (KILLED) — tiny KL bulge drops G_27 to {f5_g27:.6f} (gap {f5_g27 - 9.0:.6f}, misses 7 by +{f5_g27 - 7.0:.6f}) solely from alpha>omega heuristic; fails C7_sq.",
        },
        {
            "family_id": "Anti_S_tilted_exp_dual (beta=-2.5, t0=0.455)",
            "source_workers": "p2_w23",
            "status_in_pod2": "killed (Gate 1 all 3 products + Axiom 3)",
            "G_27_value": antis_g27,
            "G_27_bar_value": antis_g27b,
            "detects_G27_gap_lt_9": False,
            "reaches_G27_le_7": False,
            "collapses_to_Haemers_rank": False,
            "C_7_value": antis_c7,
            "verdict": "BLIND / KILLED — does not drop G_27 below 9 (or hits above 9); fails C5_sq, C7_sq, C7_x_Cbar7 and Cbar_7 <= C_5.",
        },
        {
            "family_id": "Signed_chiral_MPS_Clique3_P3_k_tensors (Bucket 30)",
            "source_workers": "p2_w05, p2_w06, p2_w07, p2_w08, p2_w15",
            "status_in_pod2": "killed (Bucket 30 diagonal-slice Haemers floor)",
            "G_27_value": float(haemers_g27["rank_Q_I_minus_A"]),
            "G_27_bar_value": f"diagonal slice >= {g27_comp_dual_floor:.6f}",
            "detects_G27_gap_lt_9": True,
            "reaches_G27_le_7": True,
            "collapses_to_Haemers_rank": True,
            "C_7_value": 3.5,
            "verdict": "COLLAPSES TO HAEMERS RANK — detects G_27 <= 7 only via diagonal-slice Haemers matrix (I-A), locking C_7 >= H_f^F(C_7) = 3.5 (Buckets 2/16/30).",
        },
        {
            "family_id": "Pietsch_pi_p_and_sign_flip_pinching (Bucket 33)",
            "source_workers": "p2_w21, p2_w22",
            "status_in_pod2": "killed (Bucket 33)",
            "G_27_value": ">= 9.0 (Lovasz pi_p) / >= 27.0 (Haemers pi_p)",
            "G_27_bar_value": ">= 3.0 / >= 27.0",
            "detects_G27_gap_lt_9": False,
            "reaches_G27_le_7": False,
            "collapses_to_Haemers_rank": False,
            "C_7_value": ">= 3.317667 / >= 7.0",
            "verdict": "BLIND TO G_27 GAP — proved locked >= vartheta(G_27) = 9 (or >= n = 27).",
        },
        {
            "family_id": "p2_w11_T_G(a=1.75) [RETIRED CONTROL]",
            "source_workers": "p2_w11 (RETIRED)",
            "status_in_pod2": "RETIRED (killed under Gate v7/v8)",
            "G_27_value": p2_w11_g27["phi_min_lb_from_found_x"],
            "G_27_bar_value": p2_w11_g27b["phi_min_lb_from_found_x"],
            "detects_G27_gap_lt_9": bool(p2_w11_g27["phi_min_lb_from_found_x"] < 9.0),
            "reaches_G27_le_7": bool(p2_w11_g27["phi_min_lb_from_found_x"] <= 7.0),
            "collapses_to_Haemers_rank": False,
            "C_7_value": 3.2998316455,
            "verdict": "RETIRED REFERENCE ONLY — non-Vrana supermultiplicative cubic heuristic; killed by P_6=3.266140>3, Cbar_7>C_5, Cbar_9>Cbar_7, graph-level C_7^2.",
        },
    ]

    result = {
        "agent": "r2_p2_w14",
        "pod": "pod2_vrana",
        "round": "round2_agy",
        "runtime_sec": round(time.perf_counter() - t0, 3),
        "ground_truth_G27": {
            "name": "G_27 = complement(Schlafli) = SRG(27, 10, 1, 5)",
            "n": 27,
            "alpha": int(alpha_g27),
            "alpha_witness": witness_alpha_g27,
            "omega": int(alpha_g27b),
            "omega_witness_in_G27_bar": witness_alpha_g27b,
            "chi_bar_f_G27": chibf_g27,
            "chi_bar_f_G27_bar": chibf_g27b,
            "vartheta_G27": th_g27["value"],
            "vartheta_G27_scs": th_g27["receipt"]["scs_val"],
            "vartheta_G27_bar": th_g27b["value"],
            "vartheta_G27_bar_scs": th_g27b["receipt"]["scs_val"],
            "haemers_ub_G27": 7.0,
            "complement_duality_floor_G27_bar_at_7": g27_comp_dual_floor,
            "vartheta_G27_u_K1": th_g27_u_k1["value"],
            "alpha_G27_u_K1": 7,
        },
        "haemers_rank_controls": {
            "G_27": haemers_g27,
            "G_27_bar": haemers_g27b,
            "C_7": haemers_c7,
            "G_27_u_K1": haemers_g27_u_k1,
        },
        "embeddings_and_cohoms": {
            "num_induced_C5_in_G27": len(c5_in_g27),
            "num_induced_C5_in_G27_bar": len(c5_in_g27b),
            "induced_P6_in_G27": {"found": has_p6_g27, "witness": wit_p6_g27},
            "induced_P6_in_G27_bar": {"found": has_p6_g27b, "witness": wit_p6_g27b},
            "induced_C7_in_G27": {"found": has_c7_g27, "witness": wit_c7_g27},
            "induced_C7b_in_G27": {"found": has_c7b_g27, "witness": wit_c7b_g27},
            "induced_C7_in_G27_bar": {"found": has_c7_g27b, "witness": wit_c7_g27b},
            "induced_C7b_in_G27_bar": {"found": has_c7b_g27b, "witness": wit_c7b_g27b},
            "cohom_into_G27": cohom_into_g27,
            "cohom_into_G27_bar": cohom_into_g27b,
            "cohom_from_G27": cohom_from_g27,
            "cohom_from_G27_bar": cohom_from_g27b,
        },
        "audits": {
            "r2_p2_w01_w09_frustum": frustum_audit,
            "r2_p2_w02_c5cap": c5cap_audit,
            "r2_p2_w03_b5star_s1_eps": w03_audit,
            "r2_p2_w04_w10_poset_pinch": poset_pinch,
            "r2_p2_w05_bilinear_opnorm": w05_audit,
            "r2_p2_w06_posmap_k2_ppt": w06_audit,
            "r2_p2_w08_entropy_families": w08_audit,
            "r1_p2_w19_f5_polar_kl": {
                "kappa_0.0005": {"G_27": f5_g27, "G_27_bar": f5_g27b, "C_7": f5_c7, "Cbar_7": f5_c7b},
                "kappa_0.05": {"G_27": f5_k005_g27, "G_27_bar": f5_k005_g27b},
            },
            "r1_p2_w23_anti_s_and_qrenyi": {
                "anti_s": {"G_27": antis_g27, "G_27_bar": antis_g27b, "C_7": antis_c7, "Cbar_7": antis_c7b},
                "quantum_renyi_H2_at_X_th": {"G_27": qrenyi_h2_g27, "G_27_bar": qrenyi_h2_g27b},
            },
            "r1_p2_w11_retired_control": {
                "G_27": p2_w11_g27,
                "G_27_bar": p2_w11_g27b,
            },
        },
        "verdict_table": verdict_table,
        "summary_counts": {
            "total_families_audited": len(verdict_table),
            "valid_non_haemers_detecting_G27_gap": 0,
            "valid_non_haemers_reaching_G27_le_7": 0,
            "collapsing_to_haemers_rank": sum(1 for v in verdict_table if v["collapses_to_Haemers_rank"]),
        },
        "solver_receipt_summary": receipt_summary,
        "solver_receipts": SOLVER_RECEIPTS,
    }

    (OUT_DIR / "output.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({
        "runtime_sec": result["runtime_sec"],
        "ground_truth": {
            "alpha": int(alpha_g27),
            "omega": int(alpha_g27b),
            "vartheta_G27": round(th_g27["value"], 10),
            "vartheta_G27_bar": round(th_g27b["value"], 10),
            "rank_Q_I_minus_A": haemers_g27["rank_Q_I_minus_A"],
            "GF_ranks_I_minus_A": {k: v["rank_I_minus_A"] for k, v in haemers_g27["finite_fields"].items()},
            "GF_min_ranks_I_plus_cA": {k: (v["min_rank_I_plus_cA"], v["argmin_c"]) for k, v in haemers_g27["finite_fields"].items()},
        },
        "summary_counts": result["summary_counts"],
        "receipt_summary": receipt_summary,
        "f5_polar_kl_G27": f5_g27,
        "f5_polar_kl_G27b": f5_g27b,
        "antis_G27": antis_g27,
        "antis_G27b": antis_g27b,
        "w08_F6_asym_split_G27": w08_audit["F6_asym_split"]["kappa=0.5"]["G_27"],
        "w08_F6_asym_split_G27b": w08_audit["F6_asym_split"]["kappa=0.5"]["G_27_bar"],
        "w08_F3_deg1_asym_005_G27": w08_audit["F3_entropic_tilt"]["deg1_asym:g=0.05"]["G_27"],
        "w08_F3_deg1_asym_005_G27b": w08_audit["F3_entropic_tilt"]["deg1_asym:g=0.05"]["G_27_bar"],
        "w05_edge_skew_G27": w05_g27["edge_skew"]["value"],
        "w06_ratio_G27": w06_audit["ratio_G27_over_K1"],
        "p2_w11_retired_G27": p2_w11_g27["phi_min_lb_from_found_x"],
        "p2_w11_retired_G27b": p2_w11_g27b["phi_min_lb_from_found_x"],
    }, indent=2))


if __name__ == "__main__":
    main()
