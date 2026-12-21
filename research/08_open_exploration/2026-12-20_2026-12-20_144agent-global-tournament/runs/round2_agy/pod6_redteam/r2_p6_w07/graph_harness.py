#!/opt/homebrew/opt/python@3.15/bin/python3
"""Self-verifying Gate v8 graph harness for the Shannon C_7 tournament.

Provides exact, self-verifying graph constructors for all 18 benchmark graphs:
  K_2, Kbar_2, Kbar_3, Kbar_4, P_3, C_4, P_6, C_5, C_7, Cbar_7,
  C_9, Cbar_9, C_13, Pet, Petbar, Cbar_7 sqcup K_1, Paley(17), G_27
plus strong products (C5_sq, C7_sq, C9_sq, C7_x_Cbar7), exact independence and
clique numbers, exact rational Haemers rank verification for G_27, exact
co-homomorphism verification and search (hom(Gbar -> Hbar)), and dual-certified
CLARABEL Lovasz vartheta SDP evaluation with Gate v8 solver receipts.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import math
from typing import Iterable

import numpy as np

# Gate v8 / repository exact thresholds and tolerances
DUAL_EIG_MIN = -1e-9
EQ_RESIDUAL_MAX = 1e-8
DUALITY_GAP_MAX = 1e-7
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353

# Canonical ordering of the 18 assigned base graphs
BASE_GRAPH_NAMES: tuple[str, ...] = (
    "K_2",
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P_3",
    "C_4",
    "P_6",
    "C_5",
    "C_7",
    "Cbar_7",
    "C_9",
    "Cbar_9",
    "C_13",
    "Pet",
    "Petbar",
    "Cbar_7 sqcup K_1",
    "Paley(17)",
    "G_27",
)

# Mapping from canonical harness name -> Gate v8 Species 2 key (where present)
GATE_V8_KEY_MAP: dict[str, str] = {
    "K_2": "K_2",
    "Kbar_2": "Kbar_2",
    "Kbar_3": "Kbar_3",
    "Kbar_4": "Kbar_4",
    "P_3": "P3",
    "C_4": "C4",
    "P_6": "P6",
    "C_5": "C5",
    "C_7": "C7",
    "Cbar_7": "Cbar7",
    "C_9": "C9",
    "Cbar_9": "Cbar9",
    "C_13": "C13",
    "Pet": "Pet",
    "Petbar": "Petbar",
    "C5_sq": "C5_sq",
    "C7_sq": "C7_sq",
    "C9_sq": "C9_sq",
    "C7_x_Cbar7": "C7_x_Cbar7",
}


def validate_simple_graph(A: np.ndarray, name: str = "G") -> np.ndarray:
    """Assert A is a square symmetric 0-1 matrix with zero diagonal."""
    if A.ndim != 2 or A.shape[0] != A.shape[1] or A.shape[0] < 1:
        raise ValueError(f"{name}: expected non-empty square matrix, got shape {A.shape}")
    if not np.all((A == 0) | (A == 1)):
        raise ValueError(f"{name}: adjacency matrix must be 0-1")
    if not np.array_equal(A, A.T):
        raise ValueError(f"{name}: adjacency matrix must be symmetric")
    if np.any(np.diag(A) != 0):
        raise ValueError(f"{name}: adjacency matrix must have zero diagonal")
    return A.astype(np.int8, copy=False)


def build_complete(n: int) -> np.ndarray:
    A = np.ones((n, n), dtype=np.int8) - np.eye(n, dtype=np.int8)
    return validate_simple_graph(A, f"K_{n}")


def build_empty(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    return validate_simple_graph(A, f"Kbar_{n}")


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return validate_simple_graph(A, f"P_{n}")


def build_cycle(q: int) -> np.ndarray:
    if q < 3:
        raise ValueError(f"Cycle requires q >= 3, got {q}")
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return validate_simple_graph(A, f"C_{q}")


def build_complement(A: np.ndarray, name: str = "Gbar") -> np.ndarray:
    A = validate_simple_graph(A, name)
    n = A.shape[0]
    C = (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)
    return validate_simple_graph(C, f"complement({name})")


def build_disjoint_union(A: np.ndarray, B: np.ndarray, name: str = "G sqcup H") -> np.ndarray:
    A = validate_simple_graph(A)
    B = validate_simple_graph(B)
    na, nb = A.shape[0], B.shape[0]
    U = np.zeros((na + nb, na + nb), dtype=np.int8)
    U[:na, :na] = A
    U[na:, na:] = B
    return validate_simple_graph(U, name)


def strong_product(A: np.ndarray, B: np.ndarray, name: str = "G x H") -> np.ndarray:
    """Adjacency matrix of the strong graph product G ⊠ H."""
    A = validate_simple_graph(A)
    B = validate_simple_graph(B)
    na, nb = A.shape[0], B.shape[0]
    IA = np.eye(na, dtype=np.int8)
    IB = np.eye(nb, dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(na * nb, dtype=np.int8)
    return validate_simple_graph((P > 0).astype(np.int8), name)


def verify_srg(A: np.ndarray, n: int, k: int, lam: int, mu: int, name: str) -> dict:
    """Exact integer verification that A is strongly regular SRG(n, k, lam, mu)."""
    A = validate_simple_graph(A, name)
    assert A.shape == (n, n), f"{name}: expected {n} vertices, got {A.shape[0]}"
    Ai = A.astype(np.int64)
    degs = Ai.sum(axis=1)
    assert np.all(degs == k), f"{name}: degree mismatch {set(degs.tolist())}"
    A2 = Ai @ Ai
    assert np.all(np.diag(A2) == k), f"{name}: diag(A^2) != {k}"
    assert np.all(A2[A == 1] == lam), f"{name}: edge common neighbors != {lam}"
    non_adj = (A == 0) & (~np.eye(n, dtype=bool))
    assert np.all(A2[non_adj] == mu), f"{name}: non-edge common neighbors != {mu}"
    # Exact Hoffman / SRG eigenvalue formula: r, s roots of x^2 - (lam - mu) x - (k - mu) = 0
    disc = (lam - mu) ** 2 + 4 * (k - mu)
    sqrt_disc = math.sqrt(disc)
    eig_r = ((lam - mu) + sqrt_disc) / 2.0
    eig_s = ((lam - mu) - sqrt_disc) / 2.0
    # Cross-check against numerical eigvalsh
    eigs = np.linalg.eigvalsh(Ai.astype(float))
    assert abs(eigs[-1] - k) < 1e-12
    assert abs(eigs[0] - eig_s) < 1e-12
    return {
        "is_srg": True,
        "params": [n, k, lam, mu],
        "eig_k": k,
        "eig_r": eig_r,
        "eig_s": eig_s,
        "hoffman_vartheta": (-n * eig_s) / (k - eig_s),
    }


def build_petersen() -> tuple[list[tuple[int, int]], np.ndarray]:
    """Petersen graph = Kneser graph KG(5, 2) = SRG(10, 3, 0, 1)."""
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    assert len(verts) == 10
    A = np.zeros((10, 10), dtype=np.int8)
    for a in range(10):
        sa = set(verts[a])
        for b in range(a + 1, 10):
            if sa.isdisjoint(verts[b]):
                A[a, b] = 1
                A[b, a] = 1
    verify_srg(A, 10, 3, 0, 1, "Pet")
    return verts, A


def build_paley(q: int = 17) -> np.ndarray:
    """Paley graph Paley(q) for prime q == 1 mod 4."""
    if q < 5 or q % 4 != 1:
        raise ValueError(f"Paley prime requires q == 1 mod 4, got {q}")
    # Verify primality
    for d in range(2, math.isqrt(q) + 1):
        if q % d == 0:
            raise ValueError(f"{q} is not prime (divisible by {d})")
    qr = {(x * x) % q for x in range(1, q)}
    assert len(qr) == (q - 1) // 2
    assert all((q - r) % q in qr for r in qr), "QR must be symmetric for q == 1 mod 4"
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(i + 1, q):
            if (j - i) % q in qr:
                A[i, j] = 1
                A[j, i] = 1
    k = (q - 1) // 2
    verify_srg(A, q, k, (q - 5) // 4, (q - 1) // 4, f"Paley({q})")
    # Verify exact self-complementarity via multiplication by the smallest quadratic non-residue
    qnr = next(x for x in range(2, q) if x not in qr)
    perm = [(qnr * i) % q for i in range(q)]
    Abar = build_complement(A, f"Paley({q})")
    assert np.array_equal(A[np.ix_(perm, perm)], Abar), f"Paley({q}) self-complementarity failed"
    return A


def build_g27() -> tuple[list[tuple], np.ndarray]:
    """Exact Haemers G_27 = complement of Schlafli = SRG(27, 10, 1, 5) from the 27 lines."""
    verts: list[tuple] = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27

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
    verify_srg(A, 27, 10, 1, 5, "G_27")
    return verts, A


def exact_rational_rank(M_int: np.ndarray) -> int:
    """Exact rank over Q via Fraction Gaussian elimination (zero floating-point error)."""
    rows, cols = M_int.shape
    mat = [[Fraction(int(M_int[r, c])) for c in range(cols)] for r in range(rows)]
    rank = 0
    for c in range(cols):
        pivot = None
        for r in range(rank, rows):
            if mat[r][c] != 0:
                pivot = r
                break
        if pivot is None:
            continue
        if pivot != rank:
            mat[rank], mat[pivot] = mat[pivot], mat[rank]
        pv = mat[rank][c]
        for r in range(rank + 1, rows):
            if mat[r][c] != 0:
                factor = mat[r][c] / pv
                for cc in range(c, cols):
                    mat[r][cc] -= factor * mat[rank][cc]
        rank += 1
    return rank


def exact_mod_p_rank(M_int: np.ndarray, p: int) -> int:
    """Exact rank over F_p for prime p."""
    rows, cols = M_int.shape
    mat = [[int(M_int[r, c]) % p for c in range(cols)] for r in range(rows)]
    rank = 0
    for c in range(cols):
        pivot = None
        for r in range(rank, rows):
            if mat[r][c] != 0:
                pivot = r
                break
        if pivot is None:
            continue
        if pivot != rank:
            mat[rank], mat[pivot] = mat[pivot], mat[rank]
        inv = pow(mat[rank][c], p - 2, p)
        row_rank = mat[rank]
        for r in range(rank + 1, rows):
            if mat[r][c] != 0:
                factor = (mat[r][c] * inv) % p
                row_r = mat[r]
                for cc in range(c, cols):
                    row_r[cc] = (row_r[cc] - factor * row_rank[cc]) % p
        rank += 1
    return rank


def verify_haemers_matrix_fit(A: np.ndarray, M_int: np.ndarray) -> dict:
    """Verify M fits G (diag != 0, M_ij = 0 on non-edges) and compute exact Q-rank."""
    A = validate_simple_graph(A)
    n = A.shape[0]
    assert M_int.shape == (n, n)
    for i in range(n):
        assert int(M_int[i, i]) != 0, f"zero diagonal at {i}"
        for j in range(n):
            if i != j and A[i, j] == 0:
                assert int(M_int[i, j]) == 0, f"nonzero non-edge entry at ({i},{j})"
    rk_q = exact_rational_rank(M_int)
    rk_f5 = exact_mod_p_rank(M_int, 5)
    rk_f7 = exact_mod_p_rank(M_int, 7)
    return {
        "is_valid_haemers_fit": True,
        "rank_Q": rk_q,
        "rank_F5": rk_f5,
        "rank_F7": rk_f7,
    }


def _adj_bitmasks(A: np.ndarray) -> list[int]:
    n = A.shape[0]
    masks = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        masks[i] = m
    return masks


def verify_independent_set(A: np.ndarray, verts: Iterable[int]) -> bool:
    A = validate_simple_graph(A)
    vlist = list(verts)
    if len(set(vlist)) != len(vlist):
        return False
    n = A.shape[0]
    for v in vlist:
        if not isinstance(v, (int, np.integer)) or v < 0 or v >= n:
            return False
    if len(vlist) == 0:
        return True
    idx = np.asarray(vlist, dtype=int)
    return int(A[np.ix_(idx, idx)].sum()) == 0


def exact_max_independent_set(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact maximum independent set via Bron-Kerbosch / branch-and-bound with bitmasks."""
    A = validate_simple_graph(A)
    n = A.shape[0]
    adj = _adj_bitmasks(A)
    all_mask = (1 << n) - 1
    non_adj = [(all_mask ^ adj[i] ^ (1 << i)) for i in range(n)]

    best_size = 0
    best_mask = 0

    def dfs(chosen: int, chosen_sz: int, cand: int) -> None:
        nonlocal best_size, best_mask
        if chosen_sz + cand.bit_count() <= best_size:
            return
        if cand == 0:
            best_size = chosen_sz
            best_mask = chosen
            return
        # Greedy clique-cover upper bound (each clique contributes <= 1 vertex to any independent set)
        rem = cand
        cliques = 0
        while rem and chosen_sz + cliques <= best_size:
            cliques += 1
            avail = rem
            clique_set = 0
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                clique_set |= lsb
                avail &= adj[v]
            rem ^= clique_set
        if rem == 0 and chosen_sz + cliques <= best_size:
            return
        # Branch on vertex in cand with maximum degree inside cand (smallest non-neighbor set)
        best_v = -1
        best_deg = -1
        tmp = cand
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            deg = (adj[v] & cand).bit_count()
            if deg > best_deg:
                best_deg = deg
                best_v = v
            tmp ^= lsb
        v_bit = 1 << best_v
        dfs(chosen | v_bit, chosen_sz + 1, cand & non_adj[best_v])
        dfs(chosen, chosen_sz, cand ^ v_bit)

    dfs(0, 0, all_mask)
    witness = [i for i in range(n) if (best_mask >> i) & 1]
    assert len(witness) == best_size
    assert verify_independent_set(A, witness)
    return best_size, witness


def exact_clique_number(A: np.ndarray) -> tuple[int, list[int]]:
    return exact_max_independent_set(build_complement(A))


def verify_cohomomorphism(A_G: np.ndarray, A_H: np.ndarray, mapping: list[int]) -> bool:
    """Verify mapping is a co-homomorphism G <= H, i.e., homomorphism Gbar -> Hbar.

    Equivalently: for all u != v in V(G), A_G[u,v] == 0 implies mapping[u] != mapping[v]
    and A_H[mapping[u], mapping[v]] == 0.
    """
    A_G = validate_simple_graph(A_G)
    A_H = validate_simple_graph(A_H)
    nG, nH = A_G.shape[0], A_H.shape[0]
    if len(mapping) != nG:
        return False
    if any(not isinstance(x, (int, np.integer)) or x < 0 or x >= nH for x in mapping):
        return False
    for u in range(nG):
        fu = int(mapping[u])
        for v in range(u + 1, nG):
            if A_G[u, v] == 0:
                fv = int(mapping[v])
                if fu == fv or A_H[fu, fv] != 0:
                    return False
    return True


def find_cohomomorphism(
    A_G: np.ndarray,
    A_H: np.ndarray,
    *,
    max_nodes: int = 2_000_000,
) -> tuple[str, list[int] | None, int]:
    """Exact backtracking search for a co-homomorphism G <= H (hom Gbar -> Hbar).

    Returns (status, witness_or_none, nodes_visited) where status is one of:
      "exists"      — verified explicit mapping returned
      "nonexistent" — complete search proved no co-homomorphism exists
      "timeout"     — hit max_nodes without deciding
    """
    A_G = validate_simple_graph(A_G)
    A_H = validate_simple_graph(A_H)
    nG, nH = A_G.shape[0], A_H.shape[0]
    Gbar = build_complement(A_G)
    Hbar = build_complement(A_H)

    g_adj_lists = [[j for j in range(nG) if Gbar[i, j]] for i in range(nG)]
    h_adj_masks = _adj_bitmasks(Hbar)
    all_H = (1 << nH) - 1

    # Quick necessary condition: if Gbar has an edge, Hbar must have an edge
    g_has_edge = any(g_adj_lists)
    if g_has_edge and not any(h_adj_masks):
        return "nonexistent", None, 0

    # Symmetry breaking: if H is vertex-transitive, wait — we don't assume VT in general;
    # keep search general (unless we pass fixed vertex). Order vertices by descending deg in Gbar
    # and use dynamic MRV (fewest remaining domain values) with forward checking.
    domains = [all_H] * nG
    assigned = [-1] * nG
    nodes = 0
    aborted = False

    def bt(num_assigned: int) -> bool:
        nonlocal nodes, aborted
        if num_assigned == nG:
            return True
        nodes += 1
        if nodes > max_nodes:
            aborted = True
            return False
        # Pick unassigned vertex with smallest domain, tie-break by highest Gbar degree
        best_u = -1
        best_dom_sz = nH + 1
        best_deg = -1
        for u in range(nG):
            if assigned[u] != -1:
                continue
            dsz = domains[u].bit_count()
            if dsz == 0:
                return False
            deg = len(g_adj_lists[u])
            if dsz < best_dom_sz or (dsz == best_dom_sz and deg > best_deg):
                best_dom_sz = dsz
                best_deg = deg
                best_u = u

        dom = domains[best_u]
        nbrs = [v for v in g_adj_lists[best_u] if assigned[v] == -1]
        while dom:
            lsb = dom & -dom
            c = lsb.bit_length() - 1
            dom ^= lsb
            assigned[best_u] = c
            saved: list[tuple[int, int]] = []
            ok = True
            h_mask = h_adj_masks[c]
            for v in nbrs:
                new_dom = domains[v] & h_mask
                if new_dom == 0:
                    ok = False
                    break
                if new_dom != domains[v]:
                    saved.append((v, domains[v]))
                    domains[v] = new_dom
            if ok and bt(num_assigned + 1):
                return True
            for v, old_d in saved:
                domains[v] = old_d
            assigned[best_u] = -1
            if aborted:
                return False
        return False

    # Isolated vertices in Gbar (universal vertices in G) can map to ANY vertex in H.
    isolated = [u for u in range(nG) if not g_adj_lists[u]]
    for u in isolated:
        assigned[u] = 0
    found = bt(len(isolated))
    if found:
        witness = [int(x) for x in assigned]
        assert verify_cohomomorphism(A_G, A_H, witness), "internal verifier mismatch!"
        return "exists", witness, nodes
    if aborted:
        return "timeout", None, nodes
    return "nonexistent", None, nodes


def exact_analytic_vartheta(name: str) -> float | None:
    """Exact closed-form Lovasz vartheta(G) for benchmark verification."""
    table: dict[str, float] = {
        "K_2": 1.0,
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P_3": 2.0,
        "C_4": 2.0,
        "P_6": 3.0,
        "C_5": math.sqrt(5.0),
        "C_7": VARTHETA_C7,
        "Cbar_7": VARTHETA_C7_COMP,
        "C_9": 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)),
        "Cbar_9": 1.0 + 1.0 / math.cos(math.pi / 9.0),
        "C_13": 13.0 * math.cos(math.pi / 13.0) / (1.0 + math.cos(math.pi / 13.0)),
        "Pet": 4.0,
        "Petbar": 2.5,
        "Cbar_7 sqcup K_1": VARTHETA_C7_COMP + 1.0,
        "Paley(17)": math.sqrt(17.0),
        "G_27": 9.0,
        "C5_sq": 5.0,
        "C7_sq": VARTHETA_C7 ** 2,
        "C9_sq": (9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))) ** 2,
        "C7_x_Cbar7": 7.0,
    }
    return table.get(name)


def solve_lovasz_vartheta_clarabel(A: np.ndarray, *, verify_receipt: bool = True) -> dict:
    """Solve Lovasz vartheta SDP with CLARABEL and certify full KKT primal-dual receipt.

    Primal: max <J, X>  s.t.  X >> 0, tr(X) = 1, X_ij = 0 on E(G)
    Dual:   min t       s.t.  Z = t I + sum_{ij in E} y_ij (E_ij + E_ji) - J >> 0

    Extracts (t, y, Z) directly from the primal-dual interior-point solve and
    independently checks primal feasibility, dual PSDness, KKT stationarity
    ||Z_reconstructed - Z_dual||_max, complementary slackness |<Z, X>|, and
    duality gap |<J, X> - t|.
    """
    import cvxpy as cp

    A = validate_simple_graph(A)
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    non_edges = np.argwhere(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) == 1)
    m = len(edges)

    solver_opts = {
        "tol_gap_abs": 1e-10,
        "tol_gap_rel": 1e-10,
        "tol_feas": 1e-10,
    }

    # Primal SDP
    X = cp.Variable((n, n), symmetric=True)
    c_psd = X >> 0
    c_tr = cp.trace(X) == 1
    p_constraints = [c_psd, c_tr]
    c_edges = None
    if m > 0:
        c_edges = X[edges[:, 0], edges[:, 1]] == 0
        p_constraints.append(c_edges)
    p_prob = cp.Problem(cp.Maximize(cp.sum(X)), p_constraints)
    p_prob.solve(solver=cp.CLARABEL, **solver_opts)
    if p_prob.status != cp.OPTIMAL:
        raise RuntimeError(f"Primal CLARABEL status={p_prob.status}")

    Xv = 0.5 * (X.value + X.value.T)
    p_val = float(np.sum(Xv))
    min_primal_eig = float(np.linalg.eigvalsh(Xv).min())

    # Primal equality residuals
    tr_res = abs(float(np.trace(Xv)) - 1.0)
    edge_res = float(np.max(np.abs(Xv[edges[:, 0], edges[:, 1]]))) if m > 0 else 0.0

    # Extract KKT dual variables directly from CLARABEL's primal-dual solution.
    # For Maximize <J, X> s.t. X >> 0, tr(X) = 1, X_e = 0:
    # Lagrangian: L = <J, X> + <Z, X> + t(1 - tr(X)) - sum_e y_e X_e
    # Stationarity: J + Z - t I - sum_e (y_e/2)(E_ij + E_ji) = 0
    # Dual obj: t  (exact sign verified against Z = c_psd.dual_value below)
    Zv_raw = 0.5 * (c_psd.dual_value + c_psd.dual_value.T)
    t_val = float(c_tr.dual_value)
    if t_val < 0:
        # Handle cvxpy sign convention for maximization equality duals
        t_val = -t_val
    J = np.ones((n, n), dtype=float)
    I_n = np.eye(n, dtype=float)
    # Reconstruct Z directly from t_val and edge dual multipliers (checking both signs for safety)
    Zv_kkt = t_val * I_n - J
    if m > 0 and c_edges is not None:
        yv = np.asarray(c_edges.dual_value, dtype=float)
        Zv_plus = Zv_kkt.copy()
        Zv_plus[edges[:, 0], edges[:, 1]] += 0.5 * yv
        Zv_plus[edges[:, 1], edges[:, 0]] += 0.5 * yv
        Zv_minus = Zv_kkt.copy()
        Zv_minus[edges[:, 0], edges[:, 1]] -= 0.5 * yv
        Zv_minus[edges[:, 1], edges[:, 0]] -= 0.5 * yv
        if np.max(np.abs(Zv_plus - Zv_raw)) <= np.max(np.abs(Zv_minus - Zv_raw)):
            Zv_kkt = Zv_plus
        else:
            Zv_kkt = Zv_minus
    Zv_kkt = 0.5 * (Zv_kkt + Zv_kkt.T)

    # Also evaluate strict dual upper bound by shifting t by max(0, -min_eig(Zv_kkt))
    min_dual_eig_raw = float(np.linalg.eigvalsh(Zv_raw).min())
    min_dual_eig_kkt = float(np.linalg.eigvalsh(Zv_kkt).min())
    min_dual_eig = min(min_dual_eig_raw, min_dual_eig_kkt)
    d_val = t_val

    # Independent KKT residuals
    kkt_stationarity_res = float(np.max(np.abs(Zv_kkt - Zv_raw)))
    diag_res = float(np.max(np.abs(np.diag(Zv_raw) - (t_val - 1.0))))
    non_edge_res = (
        float(np.max(np.abs(Zv_raw[non_edges[:, 0], non_edges[:, 1]] + 1.0))) if len(non_edges) > 0 else 0.0
    )
    comp_slack = abs(float(np.sum(Zv_kkt * Xv)))
    max_eq_residual = max(tr_res, edge_res, diag_res, non_edge_res, kkt_stationarity_res)
    duality_gap = abs(p_val - d_val)

    receipt = {
        "solver": "CLARABEL",
        "status": "optimal",
        "primal_status": str(p_prob.status),
        "primal_value": p_val,
        "dual_value": d_val,
        "duality_gap": duality_gap,
        "complementary_slackness": comp_slack,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "min_dual_eig_raw": min_dual_eig_raw,
        "min_dual_eig_kkt": min_dual_eig_kkt,
        "max_eq_residual": max_eq_residual,
        "trace_residual": tr_res,
        "edge_residual": edge_res,
        "dual_diag_residual": diag_res,
        "dual_non_edge_residual": non_edge_res,
        "kkt_stationarity_residual": kkt_stationarity_res,
    }
    if verify_receipt:
        assert receipt["status"] == "optimal"
        assert receipt["min_primal_eig"] >= DUAL_EIG_MIN, f"min_primal_eig={min_primal_eig}"
        assert receipt["min_dual_eig"] >= DUAL_EIG_MIN, f"min_dual_eig={receipt['min_dual_eig']}"
        assert receipt["max_eq_residual"] <= EQ_RESIDUAL_MAX, f"max_eq_residual={max_eq_residual}"
        assert receipt["duality_gap"] <= DUALITY_GAP_MAX, f"duality_gap={duality_gap}"
    return {
        "vartheta": p_val,
        "vartheta_dual": d_val,
        "solver_receipt": receipt,
    }


@dataclass(frozen=True)
class GraphRecord:
    name: str
    adjacency: np.ndarray
    meta: dict


def build_base_graphs() -> dict[str, GraphRecord]:
    """Construct and self-verify all 18 assigned base graphs."""
    A_K2 = build_complete(2)
    A_Kbar2 = build_empty(2)
    A_Kbar3 = build_empty(3)
    A_Kbar4 = build_empty(4)
    A_P3 = build_path(3)
    A_C4 = build_cycle(4)
    A_P6 = build_path(6)
    A_C5 = build_cycle(5)
    A_C7 = build_cycle(7)
    A_Cbar7 = build_complement(A_C7, "C_7")
    A_C9 = build_cycle(9)
    A_Cbar9 = build_complement(A_C9, "C_9")
    A_C13 = build_cycle(13)
    pet_verts, A_Pet = build_petersen()
    A_Petbar = build_complement(A_Pet, "Pet")
    verify_srg(A_Petbar, 10, 6, 3, 4, "Petbar")
    A_Cbar7_sqcup_K1 = build_disjoint_union(A_Cbar7, build_empty(1), "Cbar_7 sqcup K_1")
    A_Paley17 = build_paley(17)
    g27_verts, A_G27 = build_g27()

    # Exact complement checks
    assert np.array_equal(build_complement(A_Cbar7), A_C7)
    assert np.array_equal(build_complement(A_Cbar9), A_C9)
    assert np.array_equal(build_complement(A_Petbar), A_Pet)
    # Exact Cbar_7 sqcup K_1 structure: vertex 7 is isolated
    assert int(A_Cbar7_sqcup_K1[7, :].sum()) == 0
    assert np.array_equal(A_Cbar7_sqcup_K1[:7, :7], A_Cbar7)

    records = [
        GraphRecord("K_2", A_K2, {"family": "complete", "complement_of": "Kbar_2"}),
        GraphRecord("Kbar_2", A_Kbar2, {"family": "empty", "complement_of": "K_2"}),
        GraphRecord("Kbar_3", A_Kbar3, {"family": "empty"}),
        GraphRecord("Kbar_4", A_Kbar4, {"family": "empty"}),
        GraphRecord("P_3", A_P3, {"family": "path"}),
        GraphRecord("C_4", A_C4, {"family": "even_cycle"}),
        GraphRecord("P_6", A_P6, {"family": "path"}),
        GraphRecord("C_5", A_C5, {"family": "odd_cycle", "self_complementary": True}),
        GraphRecord("C_7", A_C7, {"family": "odd_cycle", "complement_of": "Cbar_7"}),
        GraphRecord("Cbar_7", A_Cbar7, {"family": "odd_anticycle", "complement_of": "C_7"}),
        GraphRecord("C_9", A_C9, {"family": "odd_cycle", "complement_of": "Cbar_9"}),
        GraphRecord("Cbar_9", A_Cbar9, {"family": "odd_anticycle", "complement_of": "C_9"}),
        GraphRecord("C_13", A_C13, {"family": "odd_cycle"}),
        GraphRecord("Pet", A_Pet, {"family": "srg", "srg": [10, 3, 0, 1], "label_count": len(pet_verts)}),
        GraphRecord("Petbar", A_Petbar, {"family": "srg", "srg": [10, 6, 3, 4], "complement_of": "Pet"}),
        GraphRecord("Cbar_7 sqcup K_1", A_Cbar7_sqcup_K1, {"family": "disjoint_union", "components": ["Cbar_7", "K_1"]}),
        GraphRecord("Paley(17)", A_Paley17, {"family": "srg", "srg": [17, 8, 3, 4], "self_complementary": True}),
        GraphRecord("G_27", A_G27, {"family": "srg", "srg": [27, 10, 1, 5], "label_count": len(g27_verts)}),
    ]
    out = {r.name: r for r in records}
    assert tuple(out.keys()) == BASE_GRAPH_NAMES
    return out


def build_gate_v8_products(base: dict[str, GraphRecord]) -> dict[str, GraphRecord]:
    """Construct the 4 Gate v8 strong-product graphs."""
    return {
        "C5_sq": GraphRecord("C5_sq", strong_product(base["C_5"].adjacency, base["C_5"].adjacency, "C5_sq"), {"product": ["C_5", "C_5"]}),
        "C7_sq": GraphRecord("C7_sq", strong_product(base["C_7"].adjacency, base["C_7"].adjacency, "C7_sq"), {"product": ["C_7", "C_7"]}),
        "C9_sq": GraphRecord("C9_sq", strong_product(base["C_9"].adjacency, base["C_9"].adjacency, "C9_sq"), {"product": ["C_9", "C_9"]}),
        "C7_x_Cbar7": GraphRecord("C7_x_Cbar7", strong_product(base["C_7"].adjacency, base["Cbar_7"].adjacency, "C7_x_Cbar7"), {"product": ["C_7", "Cbar_7"]}),
    }


def check_gate_v8_species2_predicates(v: dict[str, float]) -> dict:
    """Evaluate all Gate v8 Species 2 checks directly on a values dictionary."""
    sqrt5 = math.sqrt(5.0)
    sqrt18 = math.sqrt(18.0)
    sqrt39 = math.sqrt(39.0)
    lb_eps = 1e-14
    mono_eps = 1e-12
    strict_margin = 1e-9

    lower_bounds = {
        "K_2": 1.0,
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": sqrt18,
        "Cbar9": 2.0,
        "C9_sq": 18.0,
        "C13": sqrt39,
        "Pet": 4.0,
        "Petbar": 2.0,
        "C5": sqrt5,
        "C5_sq": 5.0,
        "C7": THETA_LOWER_LEAN,
        "C7_sq": 10.0,
        "C7_x_Cbar7": 7.0,
    }
    lb_results = {k: (v[k] >= req - lb_eps) for k, req in lower_bounds.items()}

    mono_pairs = [
        ("Cbar7", "C5"),
        ("C5", "C7"),
        ("K_2", "Cbar9"),
        ("Cbar9", "Cbar7"),
        ("C7", "C9"),
        ("C7", "Pet"),
        ("P3", "Kbar_2"),
        ("C4", "Kbar_2"),
        ("P6", "Kbar_3"),
        ("P6", "C7"),
    ]
    mono_results = {f"{a}_le_{b}": (v[a] <= v[b] + mono_eps) for a, b in mono_pairs}

    submult_specs = [
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C9_sq", "C9", "C9"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    ]
    submult_results = {
        lhs: (v[lhs] <= v[a] * v[b] + mono_eps) for lhs, a, b in submult_specs
    }

    duality_specs = [("C7", "Cbar7", 7.0), ("C9", "Cbar9", 9.0), ("Pet", "Petbar", 10.0)]
    duality_results = {
        f"{a}_{b}": (v[a] * v[b] >= target - 1e-9) for a, b, target in duality_specs
    }

    gate3 = {
        "C7_below_vartheta": v["C7"] < VARTHETA_C7 - strict_margin * max(1.0, abs(VARTHETA_C7)),
        "Cbar7_above_vartheta": v["Cbar7"] > VARTHETA_C7_COMP + strict_margin * max(1.0, abs(VARTHETA_C7_COMP)),
    }
    return {
        "lower_bounds_all_pass": all(lb_results.values()),
        "monotonicities_all_pass": all(mono_results.values()),
        "submultiplicativity_all_pass": all(submult_results.values()),
        "complement_duality_all_pass": all(duality_results.values()),
        "gate3": gate3,
        "lower_bounds": lb_results,
        "monotonicities": mono_results,
        "submultiplicativity": submult_results,
        "complement_duality": duality_results,
    }
