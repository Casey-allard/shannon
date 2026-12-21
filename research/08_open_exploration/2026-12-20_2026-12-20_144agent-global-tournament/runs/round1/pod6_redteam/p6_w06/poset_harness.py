#!/usr/bin/env python3
"""Reusable, self-verifying graph + co-homomorphism + Lovasz vartheta harness.

Covers the 11 core graphs of the Shannon C_7 minimal poset and calibration set:
    {K2, Kbar_2, Kbar_3, Kbar_4, P6, C5, C7, Cbar7, C9, Pet, G27}

Also exposes helper constructors for the additional gate-v7 calibration graphs
    {P3, C4, Cbar9, Petbar}
and exact strong-product / complement / verification utilities.

Mathematical convention (Vrana 2019, Prop. 3.12; MASTER_OBSTRUCTION_MAP §4 & §7):
    G <= H  (co-homomorphism)  <==>  exists homomorphism f: complement(G) -> complement(H)
            <==>  for all distinct u, v in V(G):
                  (A_G[u, v] == 0) ==> (f(u) != f(v) and A_H[f(u), f(v)] == 0).
    Under this preorder, every asymptotic spectral point phi in X(G, <=) satisfies
        G <= H ==> phi(G) <= phi(H),
    and in particular alpha(G) <= alpha(H), chi_bar(G) <= chi_bar(H), and
    vartheta(G) <= vartheta(H).
"""
from __future__ import annotations

import argparse
import json
import math
import time
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np

CORE_GRAPH_NAMES: tuple[str, ...] = (
    "K2",
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P6",
    "C5",
    "C7",
    "Cbar7",
    "C9",
    "Pet",
    "G27",
)

MINIMAL_POSET_NAMES: tuple[str, ...] = ("K2", "P6", "C5", "C7", "Cbar7", "C9", "Pet")
EXTRA_GATE_V7_NAMES: tuple[str, ...] = ("P3", "C4", "Cbar9", "Petbar")

ANALYTICAL_VARTHETA: dict[str, float] = {
    "K2": 1.0,
    "Kbar_2": 2.0,
    "Kbar_3": 3.0,
    "Kbar_4": 4.0,
    "P6": 3.0,
    "C5": math.sqrt(5.0),
    "C7": 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0)),
    "Cbar7": 1.0 + 1.0 / math.cos(math.pi / 7.0),
    "C9": 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)),
    "Pet": 4.0,
    "G27": 9.0,
    # Extra gate-v7 calibration graphs
    "P3": 2.0,
    "C4": 2.0,
    "Cbar9": 9.0 / (9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))),
    "Petbar": 2.5,
}

# Canonical known co-homomorphism witnesses G <= H (from Vrana / MASTER_OBSTRUCTION_MAP §7)
KNOWN_COHOM_HINTS: dict[tuple[str, str], list[int]] = {
    ("P3", "Kbar_2"): [0, 0, 1],
    ("C4", "Kbar_2"): [0, 0, 1, 1],
    ("P6", "Kbar_3"): [0, 0, 1, 1, 2, 2],
    ("Kbar_3", "P6"): [0, 2, 4],
    ("P6", "C7"): [0, 0, 2, 2, 4, 4],
    # C7 -> C5_bar (via closed 7-walk in C5: 0-1-2-1-2-3-4-0, composed with i -> 2i mod 5)
    ("Cbar7", "C5"): [0, 2, 4, 2, 4, 1, 3],
    # C5_bar (=C5) -> C7_bar (5-cycle 0-2-4-1-3-0 in C7_bar, composed with i -> 2i mod 5)
    ("C5", "C7"): [0, 4, 3, 2, 1],
}

# Exact expected closed-pair checks where a co-homomorphism must NOT exist
KNOWN_NON_COHOMS: tuple[tuple[str, str], ...] = (
    ("C7", "C5"),
    ("C5", "Cbar7"),
    ("C9", "C7"),
    ("Kbar_3", "C5"),
    ("Kbar_4", "C7"),
    ("Pet", "C7"),
    ("G27", "Pet"),
)


# ---------------------------------------------------------------------------
# Graph constructors & basic operations
# ---------------------------------------------------------------------------

def validate_adjacency(A: np.ndarray, name: str = "G") -> np.ndarray:
    """Assert A is a square, symmetric, 0-1 integer matrix with zero diagonal."""
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError(f"{name}: adjacency must be square, got {A.shape}")
    if not np.all((A == 0) | (A == 1)):
        raise ValueError(f"{name}: adjacency entries must be 0 or 1")
    if not np.array_equal(A, A.T):
        raise ValueError(f"{name}: adjacency must be symmetric")
    if np.any(np.diag(A) != 0):
        raise ValueError(f"{name}: adjacency diagonal must be zero")
    return A.astype(np.int8, copy=False)


def build_complete(n: int) -> np.ndarray:
    """Complete graph K_n."""
    A = np.ones((n, n), dtype=np.int8) - np.eye(n, dtype=np.int8)
    return validate_adjacency(A, f"K{n}")


def build_empty(n: int) -> np.ndarray:
    """Empty (edgeless) graph Kbar_n."""
    return validate_adjacency(np.zeros((n, n), dtype=np.int8), f"Kbar_{n}")


def build_path(n: int) -> np.ndarray:
    """Path graph P_n on n vertices 0-1-..-(n-1)."""
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return validate_adjacency(A, f"P{n}")


def build_cycle(q: int) -> np.ndarray:
    """Cycle graph C_q on q >= 3 vertices 0-1-..-(q-1)-0."""
    if q < 3:
        raise ValueError(f"Cycle requires q >= 3, got {q}")
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return validate_adjacency(A, f"C{q}")


def build_complement(A: np.ndarray, name: str = "Gbar") -> np.ndarray:
    """Complement adjacency matrix (zero diagonal)."""
    n = A.shape[0]
    C = (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)
    return validate_adjacency(C, name)


def build_kneser(n: int, k: int) -> tuple[list[tuple[int, ...]], np.ndarray]:
    """Kneser graph K(n, k): vertices are k-subsets of {0..n-1}, edge iff disjoint."""
    verts = list(combinations(range(n), k))
    m = len(verts)
    A = np.zeros((m, m), dtype=np.int8)
    sets = [set(v) for v in verts]
    for i in range(m):
        for j in range(i + 1, m):
            if sets[i].isdisjoint(sets[j]):
                A[i, j] = 1
                A[j, i] = 1
    return verts, validate_adjacency(A, f"K({n},{k})")


def build_petersen() -> tuple[list[tuple[int, ...]], np.ndarray]:
    """Petersen graph K(5, 2) = SRG(10, 3, 0, 1)."""
    verts, A = build_kneser(5, 2)
    verify_srg(A, 10, 3, 0, 1, "Pet")
    return verts, A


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
    A = validate_adjacency(A, "G27")
    verify_srg(A, 27, 10, 1, 5, "G27")
    return verts, A


def verify_srg(A: np.ndarray, n: int, k: int, lam: int, mu: int, name: str) -> None:
    """Verify A is strongly regular with exact integer parameters SRG(n, k, lam, mu)."""
    if A.shape != (n, n):
        raise AssertionError(f"{name}: expected {n} vertices, got {A.shape[0]}")
    degs = A.astype(int).sum(axis=1)
    if not np.all(degs == k):
        raise AssertionError(f"{name}: not {k}-regular: {degs}")
    A2 = A.astype(int) @ A.astype(int)
    if not np.all(np.diag(A2) == k):
        raise AssertionError(f"{name}: diag(A^2) != {k}")
    if not np.all(A2[A == 1] == lam):
        raise AssertionError(f"{name}: common neighbors on edges != {lam}")
    non_adj = (A == 0) & (~np.eye(n, dtype=bool))
    if not np.all(A2[non_adj] == mu):
        raise AssertionError(f"{name}: common neighbors on non-edges != {mu}")


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Adjacency matrix of the strong graph product G ⊠ H."""
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return validate_adjacency((P > 0).astype(np.int8), "G⊠H")


def strong_power(A: np.ndarray, d: int) -> np.ndarray:
    """Adjacency matrix of G^{⊠ d} for d >= 1."""
    if d < 1:
        raise ValueError(f"strong_power requires d >= 1, got {d}")
    out = A.copy()
    for _ in range(d - 1):
        out = strong_product(out, A)
    return out


def build_core_graphs() -> dict[str, np.ndarray]:
    """Return exact adjacency matrices for all 11 required harness graphs."""
    A7 = build_cycle(7)
    _, A_pet = build_petersen()
    _, A_g27 = build_g27()
    return {
        "K2": build_complete(2),
        "Kbar_2": build_empty(2),
        "Kbar_3": build_empty(3),
        "Kbar_4": build_empty(4),
        "P6": build_path(6),
        "C5": build_cycle(5),
        "C7": A7,
        "Cbar7": build_complement(A7, "Cbar7"),
        "C9": build_cycle(9),
        "Pet": A_pet,
        "G27": A_g27,
    }


def build_extra_gate_v7_graphs() -> dict[str, np.ndarray]:
    """Return extra graphs referenced by verify_candidate.py v7 and complement duality."""
    _, A_pet = build_petersen()
    return {
        "P3": build_path(3),
        "C4": build_cycle(4),
        "Cbar9": build_complement(build_cycle(9), "Cbar9"),
        "Petbar": build_complement(A_pet, "Petbar"),
    }


# ---------------------------------------------------------------------------
# Exact matrix rank over Q (for Haemers witness on G27)
# ---------------------------------------------------------------------------

def exact_rank_over_q(M: np.ndarray) -> int:
    """Exact rank of an integer matrix over Q using Python big-int Fraction-free Bareiss elimination."""
    rows, cols = M.shape
    A = [[int(M[i, j]) for j in range(cols)] for i in range(rows)]
    rank = 0
    prev_pivot = 1
    for c in range(cols):
        pivot_row = None
        for r in range(rank, rows):
            if A[r][c] != 0:
                pivot_row = r
                break
        if pivot_row is None:
            continue
        A[rank], A[pivot_row] = A[pivot_row], A[rank]
        pivot = A[rank][c]
        for r in range(rank + 1, rows):
            if A[r][c] == 0:
                for j in range(c + 1, cols):
                    A[r][j] = (A[r][j] * pivot) // prev_pivot
            else:
                arc = A[r][c]
                A[r][c] = 0
                for j in range(c + 1, cols):
                    A[r][j] = (A[r][j] * pivot - arc * A[rank][j]) // prev_pivot
        prev_pivot = pivot
        rank += 1
        if rank == rows:
            break
    return rank


# ---------------------------------------------------------------------------
# Exact discrete invariants: alpha(G), omega(G), chi_bar(G), odd girth
# ---------------------------------------------------------------------------

def _non_adj_masks(A: np.ndarray) -> list[int]:
    """Bitmask of non-adjacent (distinct) vertices for each vertex u."""
    n = A.shape[0]
    masks: list[int] = []
    full = (1 << n) - 1
    for u in range(n):
        adj = 0
        for v in range(n):
            if A[u, v]:
                adj |= 1 << v
        masks.append(full ^ adj ^ (1 << u))
    return masks


def _adj_masks(A: np.ndarray) -> list[int]:
    """Bitmask of adjacent vertices for each vertex u."""
    n = A.shape[0]
    masks: list[int] = []
    for u in range(n):
        adj = 0
        for v in range(n):
            if A[u, v]:
                adj |= 1 << v
        masks.append(adj)
    return masks


def verify_independent_set(A: np.ndarray, subset: list[int]) -> tuple[bool, int]:
    """Verify exact zero-conflict independence of a vertex subset."""
    if len(set(subset)) != len(subset):
        return False, -1
    n = A.shape[0]
    if any(v < 0 or v >= n for v in subset):
        return False, -1
    idx = np.asarray(subset, dtype=int)
    if len(idx) == 0:
        return True, 0
    sub = A[np.ix_(idx, idx)]
    conflicts = int(np.triu(sub, k=1).sum())
    return conflicts == 0, conflicts


def verify_clique(A: np.ndarray, subset: list[int]) -> tuple[bool, int]:
    """Verify exact clique property of a vertex subset (returns ok, missing_edges)."""
    if len(set(subset)) != len(subset):
        return False, -1
    n = A.shape[0]
    if any(v < 0 or v >= n for v in subset):
        return False, -1
    missing = 0
    for i in range(len(subset)):
        for j in range(i + 1, len(subset)):
            if A[subset[i], subset[j]] == 0:
                missing += 1
    return missing == 0, missing


def verify_clique_cover(A: np.ndarray, colors: list[int]) -> tuple[bool, int]:
    """Verify colors[v] partitions V(G) into cliques (equivalently proper coloring of Gbar)."""
    n = A.shape[0]
    if len(colors) != n:
        return False, -1
    if any(c < 0 for c in colors):
        return False, -1
    for u in range(n):
        for v in range(u + 1, n):
            if colors[u] == colors[v] and A[u, v] == 0:
                return False, -1
    return True, len(set(colors))


def exact_max_clique(A: np.ndarray) -> list[int]:
    """Exact maximum clique via bitmask Tomita/greedy-coloring branch-and-bound."""
    n = A.shape[0]
    adj = _adj_masks(A)
    best: list[int] = []

    def color_order(cand: int) -> tuple[list[int], list[int]]:
        verts: list[int] = []
        bounds: list[int] = []
        uncolored = cand
        color = 0
        while uncolored:
            color += 1
            q = uncolored
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                verts.append(v)
                bounds.append(color)
                uncolored ^= lsb
                q &= ~(lsb | adj[v])
        return verts, bounds

    def expand(cur: list[int], cand: int) -> None:
        nonlocal best
        if cand == 0:
            if len(cur) > len(best):
                best = list(cur)
            return
        verts, bounds = color_order(cand)
        for idx in range(len(verts) - 1, -1, -1):
            if len(cur) + bounds[idx] <= len(best):
                return
            v = verts[idx]
            cur.append(v)
            expand(cur, cand & adj[v])
            cur.pop()
            cand &= ~(1 << v)

    expand([], (1 << n) - 1)
    ok, missing = verify_clique(A, best)
    assert ok and missing == 0
    return sorted(best)


def exact_independence_number(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact alpha(G) and verified maximum independent set."""
    mis = exact_max_clique(build_complement(A))
    ok, conflicts = verify_independent_set(A, mis)
    assert ok and conflicts == 0
    return len(mis), mis


def exact_clique_number(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact omega(G) and verified maximum clique."""
    mc = exact_max_clique(A)
    ok, missing = verify_clique(A, mc)
    assert ok and missing == 0
    return len(mc), mc


def exact_chromatic_number(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact chi(G) and verified proper coloring via DSATUR branch-and-bound."""
    n = A.shape[0]
    if n == 0:
        return 0, []
    adj = _adj_masks(A)
    degs = [m.bit_count() for m in adj]
    if max(degs) == 0:
        return 1, [0] * n

    # Seed with exact maximum clique (strong lower bound + fixed distinct colors)
    clique = exact_max_clique(A)
    lb = len(clique)

    # Greedy upper bound
    order = clique + sorted((v for v in range(n) if v not in clique), key=lambda v: -degs[v])
    colors = [-1] * n
    best_colors = [-1] * n
    for v in order:
        used = 0
        m = adj[v]
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            if colors[u] >= 0:
                used |= 1 << colors[u]
            m ^= lsb
        c = 0
        while used & (1 << c):
            c += 1
        colors[v] = c
    best_k = max(colors) + 1
    best_colors = list(colors)
    if best_k == lb:
        return best_k, best_colors

    # Exact DSATUR search trying target k = lb, lb+1, ..., best_k-1
    def can_color(target_k: int) -> list[int] | None:
        col = [-1] * n
        adj_used = [0] * n
        for idx, v in enumerate(clique):
            col[v] = idx
            m = adj[v]
            while m:
                lsb = m & -m
                u = lsb.bit_length() - 1
                adj_used[u] |= 1 << idx
                m ^= lsb
        uncolored = [v for v in range(n) if col[v] == -1]
        full_colors = (1 << target_k) - 1

        def backtrack(remaining: int, max_used: int) -> bool:
            if remaining == 0:
                return True
            best_v = -1
            best_sat = -1
            best_deg = -1
            for v in uncolored:
                if col[v] != -1:
                    continue
                avail = full_colors & ~adj_used[v]
                if avail == 0:
                    return False
                sat = adj_used[v].bit_count()
                if sat > best_sat or (sat == best_sat and degs[v] > best_deg):
                    best_sat = sat
                    best_deg = degs[v]
                    best_v = v
            v = best_v
            avail = full_colors & ~adj_used[v]
            # Symmetry breaking on unused colors above max_used
            upper_c = min(target_k - 1, max_used + 1)
            for c in range(upper_c + 1):
                if not (avail & (1 << c)):
                    continue
                col[v] = c
                changed: list[int] = []
                bit = 1 << c
                m = adj[v]
                while m:
                    lsb = m & -m
                    u = lsb.bit_length() - 1
                    if col[u] == -1 and not (adj_used[u] & bit):
                        adj_used[u] |= bit
                        changed.append(u)
                    m ^= lsb
                if backtrack(remaining - 1, max(max_used, c)):
                    return True
                for u in changed:
                    adj_used[u] ^= bit
                col[v] = -1
            return False

        if backtrack(len(uncolored), len(clique) - 1):
            return col
        return None

    for k in range(lb, best_k):
        found = can_color(k)
        if found is not None:
            return k, found
    return best_k, best_colors


def exact_clique_cover_number(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact chi_bar(G) = chi(complement(G)) and verified clique cover partition."""
    k, colors = exact_chromatic_number(build_complement(A))
    ok, num_used = verify_clique_cover(A, colors)
    assert ok and num_used == k
    return k, colors


def exact_odd_girth(A: np.ndarray) -> int | None:
    """Exact length of shortest odd cycle in G, or None if G is bipartite."""
    n = A.shape[0]
    adj = [[v for v in range(n) if A[u, v]] for u in range(n)]
    best: int | None = None
    for s in range(n):
        dist = [-1] * n
        dist[s] = 0
        queue = [s]
        head = 0
        while head < len(queue):
            u = queue[head]
            head += 1
            du = dist[u]
            if best is not None and 2 * du + 1 >= best:
                break
            for v in adj[u]:
                if dist[v] == -1:
                    dist[v] = du + 1
                    queue.append(v)
                elif dist[v] >= du:
                    cyc = du + dist[v] + 1
                    if cyc % 2 == 1 and (best is None or cyc < best):
                        best = cyc
    return best


def is_vertex_transitive_hint(name: str) -> bool:
    """Return True for graphs known analytically to be vertex-transitive."""
    return name in {
        "K2", "Kbar_2", "Kbar_3", "Kbar_4",
        "C5", "C7", "Cbar7", "C9", "Cbar9", "C4",
        "Pet", "Petbar", "G27",
    }


def is_ordinary_homomorphism(A_G: np.ndarray, A_H: np.ndarray, mapping: list[int]) -> tuple[bool, dict]:
    """Verify ordinary graph homomorphism f: G -> H (edges map to edges)."""
    n_g, n_h = A_G.shape[0], A_H.shape[0]
    if len(mapping) != n_g:
        return False, {"reason": "length_mismatch", "expected": n_g, "got": len(mapping)}
    if any(not isinstance(x, int) or isinstance(x, bool) or x < 0 or x >= n_h for x in mapping):
        return False, {"reason": "out_of_range"}
    checked = 0
    for u in range(n_g):
        for v in range(u + 1, n_g):
            if A_G[u, v] == 1:
                checked += 1
                fu, fv = mapping[u], mapping[v]
                if fu == fv or A_H[fu, fv] == 0:
                    return False, {"reason": "edge_not_preserved", "pair": [u, v], "mapped": [fu, fv]}
    return True, {"edges_checked": checked}


# ---------------------------------------------------------------------------
# Co-homomorphism verifier & exact solver
# ---------------------------------------------------------------------------

def verify_cohomomorphism(A_G: np.ndarray, A_H: np.ndarray, mapping: list[int]) -> tuple[bool, dict]:
    """Verify f witnesses G <= H, i.e., f: complement(G) -> complement(H) is a homomorphism."""
    n_g, n_h = A_G.shape[0], A_H.shape[0]
    if len(mapping) != n_g:
        return False, {"reason": "length_mismatch", "expected": n_g, "got": len(mapping)}
    if any(not isinstance(x, int) or isinstance(x, bool) or x < 0 or x >= n_h for x in mapping):
        return False, {"reason": "out_of_range"}
    non_edges_checked = 0
    for u in range(n_g):
        for v in range(u + 1, n_g):
            if A_G[u, v] == 0:
                non_edges_checked += 1
                fu, fv = mapping[u], mapping[v]
                if fu == fv:
                    return False, {
                        "reason": "non_edge_collapsed",
                        "pair": [u, v],
                        "mapped": [fu, fv],
                    }
                if A_H[fu, fv] == 1:
                    return False, {
                        "reason": "non_edge_mapped_to_edge",
                        "pair": [u, v],
                        "mapped": [fu, fv],
                    }
    return True, {"non_edges_checked": non_edges_checked}


def find_cohomomorphism(
    A_G: np.ndarray,
    A_H: np.ndarray,
    *,
    info_G: dict[str, Any] | None = None,
    info_H: dict[str, Any] | None = None,
    known_hint: list[int] | None = None,
    target_vertex_transitive: bool = False,
    max_nodes: int = 500_000,
) -> dict[str, Any]:
    """Decide whether G <= H (co-homomorphism complement(G) -> complement(H)).

    Returns a dictionary with status in:
        - 'verified_exists'   (includes exact 'mapping' and verification info)
        - 'proved_nonexistent' (includes exact 'obstruction' proof certificate)
        - 'inconclusive'      (only if max_nodes reached)
    """
    n_g, n_h = A_G.shape[0], A_H.shape[0]

    # 1. Check supplied hint first
    if known_hint is not None:
        ok, meta = verify_cohomomorphism(A_G, A_H, known_hint)
        if ok:
            return {
                "status": "verified_exists",
                "mapping": list(known_hint),
                "method": "hint_verified",
                "check": meta,
            }

    # 2. Compute complement graphs and exact fast invariants
    BG = build_complement(A_G)
    BH = build_complement(A_H)
    edges_BG = int(BG.sum()) // 2
    edges_BH = int(BH.sum()) // 2

    # If complement(G) has no edges (G is a clique), any constant map works
    if edges_BG == 0:
        mapping = [0] * n_g
        ok, meta = verify_cohomomorphism(A_G, A_H, mapping)
        assert ok
        return {
            "status": "verified_exists",
            "mapping": mapping,
            "method": "trivial_constant_map",
            "check": meta,
        }

    if edges_BH == 0:
        return {
            "status": "proved_nonexistent",
            "obstruction": "target_is_clique_no_non_edges",
            "detail": {"edges_Gbar": edges_BG, "edges_Hbar": 0},
        }

    # 3. Exact necessary obstructions (all mathematically airtight)
    alpha_G = info_G["alpha"] if info_G is not None else exact_independence_number(A_G)[0]
    alpha_H = info_H["alpha"] if info_H is not None else exact_independence_number(A_H)[0]
    if alpha_G > alpha_H:
        return {
            "status": "proved_nonexistent",
            "obstruction": "alpha_monotonicity",
            "detail": {"alpha_G": alpha_G, "alpha_H": alpha_H},
        }

    chibar_G = info_G["chi_bar"] if info_G is not None else exact_clique_cover_number(A_G)[0]
    chibar_H = info_H["chi_bar"] if info_H is not None else exact_clique_cover_number(A_H)[0]
    if chibar_G > chibar_H:
        return {
            "status": "proved_nonexistent",
            "obstruction": "chi_bar_monotonicity",
            "detail": {"chi_bar_G": chibar_G, "chi_bar_H": chibar_H},
        }

    og_G = info_G["odd_girth_Gbar"] if info_G is not None else exact_odd_girth(BG)
    og_H = info_H["odd_girth_Gbar"] if info_H is not None else exact_odd_girth(BH)
    if og_G is not None:
        if og_H is None or og_H > og_G:
            return {
                "status": "proved_nonexistent",
                "obstruction": "odd_girth_of_complement",
                "detail": {"odd_girth_Gbar": og_G, "odd_girth_Hbar": og_H},
            }

    # Fast exact special cases:
    # G = Kbar_m (BG is complete): any m-independent set of H works
    if edges_BG == n_g * (n_g - 1) // 2 and n_g <= alpha_H:
        _, mis_H = exact_independence_number(A_H)
        mapping = mis_H[:n_g]
        ok, meta = verify_cohomomorphism(A_G, A_H, mapping)
        assert ok
        return {
            "status": "verified_exists",
            "mapping": mapping,
            "method": "mis_injection",
            "check": meta,
        }

    # H = Kbar_m (BH is complete): any proper m-coloring of BG (m-clique cover of G) works
    if edges_BH == n_h * (n_h - 1) // 2 and chibar_G <= n_h:
        _, cc_G = exact_clique_cover_number(A_G)
        mapping = cc_G
        ok, meta = verify_cohomomorphism(A_G, A_H, mapping)
        assert ok
        return {
            "status": "verified_exists",
            "mapping": mapping,
            "method": "clique_cover_projection",
            "check": meta,
        }

    # 4. Exact homomorphism search BG -> BH with MRV + forward checking + clique seeding
    adj_BG = _adj_masks(BG)
    adj_BH = _adj_masks(BH)
    deg_BG = [m.bit_count() for m in adj_BG]
    all_H = (1 << n_h) - 1

    # Seed an exact maximum clique of BG (= MIS of G) with symmetry breaking
    mis_G = exact_max_clique(BG)
    # Precompute isolated vertices of BG (can map to anything once rest is mapped)
    isolated = [u for u in range(n_g) if deg_BG[u] == 0]
    active_count = n_g - len(isolated)

    domains = [all_H] * n_g
    assigned = [-1] * n_g
    nodes = 0
    aborted = False

    def backtrack(num_assigned: int) -> bool:
        nonlocal nodes, aborted
        if num_assigned == active_count:
            return True
        nodes += 1
        if nodes > max_nodes:
            aborted = True
            return False

        # Pick unassigned active vertex with smallest domain size (tie-break highest degree in BG)
        best_u = -1
        best_sz = n_h + 1
        best_deg = -1
        for u in range(n_g):
            if assigned[u] != -1 or deg_BG[u] == 0:
                continue
            sz = domains[u].bit_count()
            if sz == 0:
                return False
            if sz < best_sz or (sz == best_sz and deg_BG[u] > best_deg):
                best_sz = sz
                best_deg = deg_BG[u]
                best_u = u

        u = best_u
        dom = domains[u]
        # Symmetry break on the very first vertex if target H is vertex-transitive
        if num_assigned == 0 and target_vertex_transitive:
            candidates = [0]
        else:
            candidates = []
            tmp = dom
            while tmp:
                lsb = tmp & -tmp
                candidates.append(lsb.bit_length() - 1)
                tmp ^= lsb

        # Unassigned neighbors of u in BG
        nbrs = []
        m = adj_BG[u]
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            if assigned[v] == -1:
                nbrs.append(v)
            m ^= lsb

        for fu in candidates:
            assigned[u] = fu
            allowed_nbr = adj_BH[fu]
            saved: list[tuple[int, int]] = []
            ok = True
            for v in nbrs:
                old = domains[v]
                new = old & allowed_nbr
                if new == 0:
                    ok = False
                    break
                if new != old:
                    saved.append((v, old))
                    domains[v] = new
            if ok and backtrack(num_assigned + 1):
                return True
            for v, old in saved:
                domains[v] = old
            assigned[u] = -1
            if aborted:
                return False
        return False

    # Seed first vertex of mis_G if H is vertex-transitive to halve/divide search tree
    if target_vertex_transitive and deg_BG[mis_G[0]] > 0:
        u0 = mis_G[0]
        assigned[u0] = 0
        saved0: list[tuple[int, int]] = []
        m0 = adj_BG[u0]
        while m0:
            lsb = m0 & -m0
            v = lsb.bit_length() - 1
            saved0.append((v, domains[v]))
            domains[v] &= adj_BH[0]
            m0 ^= lsb
        found = backtrack(1)
        if not found:
            for v, old in saved0:
                domains[v] = old
            assigned[u0] = -1
    else:
        found = backtrack(0)

    if found:
        for u in isolated:
            assigned[u] = 0
        ok, meta = verify_cohomomorphism(A_G, A_H, assigned)
        assert ok, f"Internal solver bug: {meta}"
        return {
            "status": "verified_exists",
            "mapping": list(assigned),
            "method": "exact_backtracking",
            "nodes": nodes,
            "check": meta,
        }
    if aborted:
        return {
            "status": "inconclusive",
            "nodes": nodes,
            "max_nodes": max_nodes,
        }
    return {
        "status": "proved_nonexistent",
        "obstruction": "exhaustive_backtracking",
        "nodes": nodes,
    }


# ---------------------------------------------------------------------------
# Lovasz vartheta primal + dual SDP verification via CLARABEL
# ---------------------------------------------------------------------------

def solve_lovasz_vartheta(A: np.ndarray, solver: str = "CLARABEL") -> dict[str, Any]:
    """Solve BOTH primal and dual Lovasz vartheta SDPs and return residuals."""
    import cvxpy as cp

    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    non_edges = np.argwhere(np.triu((1 - A - np.eye(n, dtype=np.int8)), k=1) == 1)

    # Primal: max 1^T X 1  s.t. X >> 0, tr(X) = 1, X_ij = 0 on E(G)
    X = cp.Variable((n, n), symmetric=True)
    p_cons = [X >> 0, cp.trace(X) == 1]
    if len(edges) > 0:
        p_cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    p_prob = cp.Problem(cp.Maximize(cp.sum(X)), p_cons)
    p_prob.solve(solver=solver)
    if p_prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or X.value is None:
        raise RuntimeError(f"Primal SDP failed: {p_prob.status}")
    Xv = 0.5 * (X.value + X.value.T)
    p_val = float(np.sum(Xv))
    p_min_eig = float(np.linalg.eigvalsh(Xv)[0])
    p_trace_err = float(abs(np.trace(Xv) - 1.0))
    p_edge_err = float(np.max(np.abs(Xv[edges[:, 0], edges[:, 1]]))) if len(edges) > 0 else 0.0

    # Dual: min t  s.t. tI - B >> 0, B_ii = 1, B_ij = 1 on non-edges
    t = cp.Variable()
    B = cp.Variable((n, n), symmetric=True)
    d_cons = [t * np.eye(n) - B >> 0, cp.diag(B) == 1]
    if len(non_edges) > 0:
        d_cons.append(B[non_edges[:, 0], non_edges[:, 1]] == 1)
    d_prob = cp.Problem(cp.Minimize(t), d_cons)
    d_prob.solve(solver=solver)
    if d_prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or B.value is None:
        raise RuntimeError(f"Dual SDP failed: {d_prob.status}")
    Bv = 0.5 * (B.value + B.value.T)
    tv = float(t.value)
    d_min_eig = float(np.linalg.eigvalsh(tv * np.eye(n) - Bv)[0])
    d_diag_err = float(np.max(np.abs(np.diag(Bv) - 1.0)))
    d_nonedge_err = float(np.max(np.abs(Bv[non_edges[:, 0], non_edges[:, 1]] - 1.0))) if len(non_edges) > 0 else 0.0

    return {
        "solver": solver,
        "primal_status": str(p_prob.status),
        "dual_status": str(d_prob.status),
        "primal_value": p_val,
        "dual_value": tv,
        "primal_dual_gap": abs(tv - p_val),
        "primal_residuals": {
            "min_eig_X": p_min_eig,
            "trace_err": p_trace_err,
            "max_edge_abs": p_edge_err,
        },
        "dual_residuals": {
            "min_eig_tI_minus_B": d_min_eig,
            "max_diag_err": d_diag_err,
            "max_nonedge_err": d_nonedge_err,
        },
    }


# ---------------------------------------------------------------------------
# Reusable functional checker against verified poset edges
# ---------------------------------------------------------------------------

def check_functional_on_poset(
    values: dict[str, float],
    cohom_edges: list[tuple[str, str]],
    graph_stats: dict[str, dict[str, Any]],
    *,
    tol: float = 1e-12,
) -> dict[str, Any]:
    """Validate a candidate functional phi(G) against all verified poset constraints."""
    failures: list[dict[str, Any]] = []
    checks = 0
    for name, val in values.items():
        if name not in graph_stats:
            continue
        alpha_v = graph_stats[name]["alpha"]
        checks += 1
        if val < alpha_v - tol:
            failures.append({"type": "validity_alpha", "graph": name, "value": val, "alpha": alpha_v})
    for g, h in cohom_edges:
        if g in values and h in values:
            checks += 1
            if values[g] > values[h] + tol:
                failures.append({"type": "monotonicity", "edge": [g, h], "phi_G": values[g], "phi_H": values[h]})
    if "C7" in values and "Cbar7" in values:
        checks += 1
        prod = values["C7"] * values["Cbar7"]
        if prod < 7.0 - 1e-9:
            failures.append({"type": "complement_duality", "pair": ["C7", "Cbar7"], "product": prod})
    return {"passed": len(failures) == 0, "checks": checks, "failures": failures}


# ---------------------------------------------------------------------------
# Full self-verification suite
# ---------------------------------------------------------------------------

def compute_hasse_diagram(names: list[str], rel: dict[tuple[str, str], str]) -> dict[str, Any]:
    """Quotient by co-homomorphism equivalence and extract Hasse cover edges."""
    def le(a: str, b: str) -> bool:
        return rel[(a, b)] == "verified_exists"

    classes: list[list[str]] = []
    rep_of: dict[str, str] = {}
    for g in names:
        placed = False
        for cls in classes:
            if le(g, cls[0]) and le(cls[0], g):
                cls.append(g)
                rep_of[g] = cls[0]
                placed = True
                break
        if not placed:
            classes.append([g])
            rep_of[g] = g

    reps = [cls[0] for cls in classes]
    covers: list[list[str]] = []
    for a in reps:
        for b in reps:
            if a == b or not le(a, b):
                continue
            has_mid = any(c not in (a, b) and le(a, c) and le(c, b) for c in reps)
            if not has_mid:
                covers.append([a, b])
    return {
        "equivalence_classes": classes,
        "cover_edges": covers,
    }


def run_full_verification(
    *,
    solve_sdp: bool = True,
    sdp_tol: float = 1e-6,
    max_nodes: int = 500_000,
) -> dict[str, Any]:
    t0 = time.monotonic()
    core = build_core_graphs()
    extras = build_extra_gate_v7_graphs()
    all_graphs = {**core, **extras}

    # 1. Exact discrete invariants for all 11 core + 4 extra graphs
    stats: dict[str, dict[str, Any]] = {}
    for name, A in all_graphs.items():
        n = int(A.shape[0])
        m = int(A.sum()) // 2
        alpha, mis = exact_independence_number(A)
        omega, mc = exact_clique_number(A)
        chibar, cc = exact_clique_cover_number(A)
        BG = build_complement(A)
        og_G = exact_odd_girth(A)
        og_Gbar = exact_odd_girth(BG)
        entry: dict[str, Any] = {
            "n": n,
            "m": m,
            "alpha": alpha,
            "mis": mis,
            "omega": omega,
            "max_clique": mc,
            "chi_bar": chibar,
            "clique_cover": cc,
            "odd_girth_G": og_G,
            "odd_girth_Gbar": og_Gbar,
            "vartheta_exact_formula": ANALYTICAL_VARTHETA.get(name),
            "in_core_11": name in CORE_GRAPH_NAMES,
            "in_minimal_poset_7": name in MINIMAL_POSET_NAMES,
        }
        if name == "G27":
            rk_q = exact_rank_over_q(np.eye(27, dtype=np.int8) - A)
            entry["haemers_matrix_rank_Q_I_minus_A"] = rk_q
            assert rk_q == 7, f"Expected exact Q-rank 7 for I - A_G27, got {rk_q}"
        stats[name] = entry

    # 2. Exact Lovasz vartheta primal+dual via CLARABEL
    sdp_results: dict[str, dict[str, Any]] = {}
    max_analytic_err = 0.0
    max_pd_gap = 0.0
    if solve_sdp:
        for name, A in all_graphs.items():
            res = solve_lovasz_vartheta(A, solver="CLARABEL")
            exact_v = ANALYTICAL_VARTHETA[name]
            err_p = abs(res["primal_value"] - exact_v)
            err_d = abs(res["dual_value"] - exact_v)
            res["analytical_value"] = exact_v
            res["primal_abs_err"] = err_p
            res["dual_abs_err"] = err_d
            res["knuth_sandwich_ok"] = (
                stats[name]["alpha"] - sdp_tol <= res["primal_value"] <= stats[name]["chi_bar"] + sdp_tol
            )
            assert err_p < sdp_tol and err_d < sdp_tol, f"SDP mismatch on {name}: {res}"
            assert res["knuth_sandwich_ok"], f"Knuth sandwich failed on {name}"
            max_analytic_err = max(max_analytic_err, err_p, err_d)
            max_pd_gap = max(max_pd_gap, res["primal_dual_gap"])
            sdp_results[name] = res

    # 3. Full 11x11 exact co-homomorphism matrix on CORE_GRAPH_NAMES
    rel_status: dict[tuple[str, str], str] = {}
    rel_details: dict[str, dict[str, Any]] = {}
    counts = {"verified_exists": 0, "proved_nonexistent": 0, "inconclusive": 0}
    cohom_edges: list[tuple[str, str]] = []
    for g in CORE_GRAPH_NAMES:
        for h in CORE_GRAPH_NAMES:
            if g == h:
                mapping = list(range(core[g].shape[0]))
                ok, meta = verify_cohomomorphism(core[g], core[h], mapping)
                assert ok
                res = {"status": "verified_exists", "mapping": mapping, "method": "identity", "check": meta}
            else:
                hint = KNOWN_COHOM_HINTS.get((g, h))
                res = find_cohomomorphism(
                    core[g],
                    core[h],
                    info_G=stats[g],
                    info_H=stats[h],
                    known_hint=hint,
                    target_vertex_transitive=is_vertex_transitive_hint(h),
                    max_nodes=max_nodes,
                )
            rel_status[(g, h)] = res["status"]
            counts[res["status"]] += 1
            rel_details[f"{g}<={h}"] = res
            if res["status"] == "verified_exists":
                cohom_edges.append((g, h))

    # 4. Verify known extra gate-v7 co-homomorphisms
    extra_cohoms: dict[str, dict[str, Any]] = {}
    for (g, h), hint in KNOWN_COHOM_HINTS.items():
        if g in core and h in core:
            continue
        res = find_cohomomorphism(
            all_graphs[g],
            all_graphs[h],
            info_G=stats[g],
            info_H=stats[h],
            known_hint=hint,
            target_vertex_transitive=is_vertex_transitive_hint(h),
            max_nodes=max_nodes,
        )
        assert res["status"] == "verified_exists", f"Expected {g}<={h}, got {res}"
        extra_cohoms[f"{g}<={h}"] = res

    # Also verify Cbar9 <= Cbar7 and Cbar7 <= C5 and C5 <= C7 and C7 <= C9 checks
    for g, h in [("Cbar9", "Cbar7"), ("Cbar9", "C5"), ("Cbar9", "C9")]:
        res = find_cohomomorphism(
            all_graphs[g],
            all_graphs[h],
            info_G=stats[g],
            info_H=stats[h],
            target_vertex_transitive=is_vertex_transitive_hint(h),
            max_nodes=max_nodes,
        )
        extra_cohoms[f"{g}<={h}"] = res

    # 5. Verify direction-guard sanity: ordinary C7 -> C5 EXISTS while co-hom C7 <= C5 DOES NOT
    ord_c7_to_c5 = [0, 1, 0, 1, 2, 3, 4]
    ok_ord, meta_ord = is_ordinary_homomorphism(core["C7"], core["C5"], ord_c7_to_c5)
    assert ok_ord, f"Expected ordinary C7 -> C5 walk: {meta_ord}"
    cohom_c7_to_c5 = verify_cohomomorphism(core["C7"], core["C5"], ord_c7_to_c5)
    assert not cohom_c7_to_c5[0]
    assert rel_status[("C7", "C5")] == "proved_nonexistent"

    # 6. Verify explicitly expected non-co-homomorphisms
    for g, h in KNOWN_NON_COHOMS:
        assert rel_status[(g, h)] == "proved_nonexistent", f"Unexpected status for {g}<={h}: {rel_status[(g, h)]}"

    # 7. Check transitivity via explicit witness composition across all verified triples
    transitivity_checked = 0
    transitivity_failures: list[dict[str, Any]] = []
    for a in CORE_GRAPH_NAMES:
        for b in CORE_GRAPH_NAMES:
            if rel_status[(a, b)] != "verified_exists":
                continue
            f_ab = rel_details[f"{a}<={b}"]["mapping"]
            for c in CORE_GRAPH_NAMES:
                if rel_status[(b, c)] != "verified_exists":
                    continue
                f_bc = rel_details[f"{b}<={c}"]["mapping"]
                composed = [f_bc[f_ab[u]] for u in range(len(f_ab))]
                ok, meta = verify_cohomomorphism(core[a], core[c], composed)
                transitivity_checked += 1
                if not ok:
                    transitivity_failures.append({"triple": [a, b, c], "meta": meta})
                elif rel_status[(a, c)] != "verified_exists":
                    transitivity_failures.append({"triple": [a, b, c], "missing_edge_status": rel_status[(a, c)]})
    assert len(transitivity_failures) == 0, f"Transitivity failures: {transitivity_failures}"

    # 8. Verify functional monotonicity of Lovasz vartheta on every verified edge
    theta_check = None
    if solve_sdp:
        theta_vals = {name: sdp_results[name]["primal_value"] for name in CORE_GRAPH_NAMES}
        theta_check = check_functional_on_poset(theta_vals, cohom_edges, stats, tol=sdp_tol)
        assert theta_check["passed"], f"vartheta failed poset check: {theta_check}"

    # 9. Verify strong-product calibration values (C5^2, C7^2, C7 x Cbar7)
    prod_checks = {
        "alpha_C5_sq": exact_independence_number(strong_product(core["C5"], core["C5"]))[0],
        "alpha_C7_sq": exact_independence_number(strong_product(core["C7"], core["C7"]))[0],
        "alpha_C7_x_Cbar7": exact_independence_number(strong_product(core["C7"], core["Cbar7"]))[0],
    }
    assert prod_checks["alpha_C5_sq"] == 5
    assert prod_checks["alpha_C7_sq"] == 10
    assert prod_checks["alpha_C7_x_Cbar7"] == 7

    # 10. Compute Hasse diagrams for the full 11-graph set and minimal 7-graph poset
    hasse_all_11 = compute_hasse_diagram(list(CORE_GRAPH_NAMES), rel_status)
    hasse_min_7 = compute_hasse_diagram(list(MINIMAL_POSET_NAMES), rel_status)

    # Complement duality checks
    comp_duality = {}
    if solve_sdp:
        comp_duality = {
            "C7_times_Cbar7": sdp_results["C7"]["primal_value"] * sdp_results["Cbar7"]["primal_value"],
            "C9_times_Cbar9": sdp_results["C9"]["primal_value"] * sdp_results["Cbar9"]["primal_value"],
            "Pet_times_Petbar": sdp_results["Pet"]["primal_value"] * sdp_results["Petbar"]["primal_value"],
        }
        assert abs(comp_duality["C7_times_Cbar7"] - 7.0) < 1e-6
        assert abs(comp_duality["C9_times_Cbar9"] - 9.0) < 1e-6
        assert abs(comp_duality["Pet_times_Petbar"] - 10.0) < 1e-6

    elapsed = round(time.monotonic() - t0, 4)

    # Compact summary matrix for readability in output.json
    symbol = {"verified_exists": 1, "proved_nonexistent": 0, "inconclusive": -1}
    matrix = {
        g: {h: symbol[rel_status[(g, h)]] for h in CORE_GRAPH_NAMES}
        for g in CORE_GRAPH_NAMES
    }

    return {
        "harness": "poset_harness.py",
        "agent": "p6_w06",
        "status": "PASS",
        "runtime_seconds": elapsed,
        "core_graphs": list(CORE_GRAPH_NAMES),
        "minimal_poset_graphs": list(MINIMAL_POSET_NAMES),
        "extra_gate_v7_graphs": list(EXTRA_GATE_V7_NAMES),
        "evidence_separation": {
            "exact_arithmetic": [
                "adjacency matrices & SRG parameters",
                "alpha(G), omega(G), chi_bar(G) with verified explicit witnesses",
                "exact Q-rank of (I - A_G27) = 7 (Bareiss elimination)",
                "co-homomorphism witnesses & non-existence proofs (obstruction or exhaustive backtracking)",
                "transitivity composition verification across all verified triples",
                "strong-product independence numbers alpha(C5^2)=5, alpha(C7^2)=10, alpha(C7 x Cbar7)=7",
                "ordinary C7->C5 walk exists while co-homomorphism C7<=C5 is proved nonexistent",
            ],
            "numerical_sdp_clarabel": [
                "primal & dual Lovasz vartheta(G) values, primal-dual gaps, feasibility residuals",
                "comparison against closed-form analytical vartheta(G) expressions",
                "numerical monotonicity & complement-duality checks",
            ],
        },
        "graph_stats": stats,
        "strong_product_checks": prod_checks,
        "lovasz_vartheta_clarabel": sdp_results,
        "sdp_summary": {
            "max_abs_err_vs_analytical": max_analytic_err,
            "max_primal_dual_gap": max_pd_gap,
            "complement_duality_products": comp_duality,
            "vartheta_poset_check": theta_check,
        },
        "cohom_matrix_counts": counts,
        "cohom_matrix_11x11": matrix,
        "cohom_witnesses_and_proofs": rel_details,
        "extra_gate_v7_cohoms": extra_cohoms,
        "direction_guard_C7_vs_C5": {
            "ordinary_hom_C7_to_C5_exists": True,
            "ordinary_hom_witness": ord_c7_to_c5,
            "ordinary_hom_check": meta_ord,
            "same_map_is_cohom": False,
            "same_map_cohom_failure": cohom_c7_to_c5[1],
            "cohom_C7_le_C5_status": rel_status[("C7", "C5")],
            "cohom_C7_le_C5_proof": rel_details["C7<=C5"],
        },
        "transitivity_check": {
            "triples_verified_by_composition": transitivity_checked,
            "failures": len(transitivity_failures),
        },
        "hasse_core_11": hasse_all_11,
        "hasse_minimal_7": hasse_min_7,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json-out", type=Path, help="Optional path to write JSON report")
    ap.add_argument("--no-sdp", action="store_true", help="Skip CLARABEL SDP verification")
    ap.add_argument("--max-nodes", type=int, default=500_000, help="Backtracking node limit per pair")
    args = ap.parse_args(argv)

    report = run_full_verification(solve_sdp=not args.no_sdp, max_nodes=args.max_nodes)
    text = json.dumps(report, indent=2)
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text + "\n", encoding="utf-8")
    else:
        print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
