#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact Gate v8 reference suite: adjacency matrices, independence numbers,
explicit co-homomorphism maps, and certified Lovasz vartheta via CLARABEL.

Focus set (r2_p4_w19):
  K_2, P_3, C_4, P_6 (<=> Kbar_3), Cbar_9, Cbar_9 <= Cbar_7, Pet, Petbar,
plus Gate v8 companion graphs:
  Kbar_2, Kbar_3, Kbar_4, C_5, C_7, Cbar_7, C_9, C_13
so every Gate v8 co-homomorphism monotonicity and complement-duality pair has
explicitly verified adjacency matrices, witnesses, and dual-solver SDPs.

Co-homomorphism convention (Vrana 2019):
  G <= H iff there exists f : V(G) -> V(H) such that for all distinct u, v in V(G),
    {u, v} not in E(G)  ==>  f(u) != f(v) and {f(u), f(v)} not in E(H).
  Equivalently, f is a graph homomorphism Gbar -> Hbar.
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


# ---------------------------------------------------------------------------
# Exact graph constructors (0-indexed, canonical vertex orderings)
# ---------------------------------------------------------------------------

def adj_complete(n: int) -> list[list[int]]:
    """K_n: edges between all distinct vertices."""
    return [[1 if i != j else 0 for j in range(n)] for i in range(n)]


def adj_edgeless(n: int) -> list[list[int]]:
    """Kbar_n: no edges."""
    return [[0] * n for _ in range(n)]


def adj_path(n: int) -> list[list[int]]:
    """P_n: vertices 0-1-...-(n-1)."""
    A = [[0] * n for _ in range(n)]
    for i in range(n - 1):
        A[i][i + 1] = 1
        A[i + 1][i] = 1
    return A


def adj_cycle(n: int) -> list[list[int]]:
    """C_n: vertices 0-1-...-(n-1)-0."""
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        j = (i + 1) % n
        A[i][j] = 1
        A[j][i] = 1
    return A


def adj_complement(A: list[list[int]]) -> list[list[int]]:
    """Complement graph Gbar."""
    n = len(A)
    return [[1 if (i != j and A[i][j] == 0) else 0 for j in range(n)] for i in range(n)]


def adj_kneser_5_2() -> tuple[list[list[int]], list[tuple[int, int]]]:
    """Petersen graph Pet = KG(5, 2).

    Vertices are the 10 unordered pairs of {0,1,2,3,4} in lexicographic order:
      0:{0,1}, 1:{0,2}, 2:{0,3}, 3:{0,4}, 4:{1,2},
      5:{1,3}, 6:{1,4}, 7:{2,3}, 8:{2,4}, 9:{3,4}.
    Two vertices are adjacent iff the pairs are disjoint.
    """
    verts = list(itertools.combinations(range(5), 2))
    n = len(verts)
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        si = set(verts[i])
        for j in range(i + 1, n):
            if si.isdisjoint(verts[j]):
                A[i][j] = 1
                A[j][i] = 1
    return A, verts


def adj_petersen_standard() -> list[list[int]]:
    """Standard pentagon+star Petersen graph (for isomorphism check vs KG(5,2))."""
    A = [[0] * 10 for _ in range(10)]
    for i in range(5):
        # Outer 5-cycle: 0-1-2-3-4-0
        A[i][(i + 1) % 5] = 1
        A[(i + 1) % 5][i] = 1
        # Spokes: i - (i+5)
        A[i][i + 5] = 1
        A[i + 5][i] = 1
        # Inner pentagram: (i+5) - (((i+2)%5)+5)
        j = ((i + 2) % 5) + 5
        A[i + 5][j] = 1
        A[j][i + 5] = 1
    return A


def verify_adj_matrix(A: list[list[int]], name: str) -> dict:
    n = len(A)
    assert n >= 1, f"{name}: empty graph"
    for i in range(n):
        assert len(A[i]) == n, f"{name}: non-square row {i}"
        assert A[i][i] == 0, f"{name}: nonzero diagonal at {i}"
        for j in range(n):
            assert A[i][j] in (0, 1), f"{name}: non-binary entry ({i},{j})"
            assert A[i][j] == A[j][i], f"{name}: asymmetric entry ({i},{j})"
    degrees = [sum(row) for row in A]
    num_edges = sum(degrees) // 2
    return {
        "n": n,
        "m": num_edges,
        "m_complement": n * (n - 1) // 2 - num_edges,
        "degrees": degrees,
        "is_regular": len(set(degrees)) == 1,
        "degree": degrees[0] if len(set(degrees)) == 1 else None,
    }


def edge_list(A: list[list[int]]) -> list[list[int]]:
    n = len(A)
    return [[i, j] for i in range(n) for j in range(i + 1, n) if A[i][j] == 1]


def find_isomorphism(A: list[list[int]], B: list[list[int]]) -> list[int] | None:
    """Exact backtracking isomorphism search (small graphs)."""
    n = len(A)
    if len(B) != n:
        return None
    degA = [sum(r) for r in A]
    degB = [sum(r) for r in B]
    if sorted(degA) != sorted(degB):
        return None
    mapping = [-1] * n
    used = [False] * n

    def bt(u: int) -> bool:
        if u == n:
            return True
        for v in range(n):
            if used[v] or degB[v] != degA[u]:
                continue
            ok = True
            for w in range(u):
                if A[u][w] != B[v][mapping[w]]:
                    ok = False
                    break
            if ok:
                mapping[u] = v
                used[v] = True
                if bt(u + 1):
                    return True
                used[v] = False
                mapping[u] = -1
        return False

    return mapping.copy() if bt(0) else None


def is_vertex_transitive(A: list[list[int]]) -> bool:
    """Exact check: for every v in V, exists automorphism mapping 0 -> v."""
    n = len(A)
    deg = [sum(r) for r in A]
    if len(set(deg)) != 1:
        return False
    for target in range(n):
        mapping = [-1] * n
        used = [False] * n
        mapping[0] = target
        used[target] = True

        def bt(u: int) -> bool:
            if u == n:
                return True
            for v in range(n):
                if used[v]:
                    continue
                ok = True
                for w in range(u):
                    if A[u][w] != A[v][mapping[w]]:
                        ok = False
                        break
                if ok:
                    mapping[u] = v
                    used[v] = True
                    if bt(u + 1):
                        return True
                    used[v] = False
                    mapping[u] = -1
            return False

        if not bt(1):
            return False
    return True


# ---------------------------------------------------------------------------
# Exact independence polynomial, alpha(G), omega(G), clique cover bar_chi(G)
# ---------------------------------------------------------------------------

def exact_independence_data(A: list[list[int]]) -> dict:
    """Exact enumeration of all independent sets for n <= 13."""
    n = len(A)
    assert n <= 16
    non_adj_mask = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if i != j and A[i][j] == 0:
                m |= 1 << j
        non_adj_mask[i] = m

    poly = [0] * (n + 1)
    max_size = 0
    max_witness: list[int] = []

    def dfs(start: int, allowed: int, current: list[int]) -> None:
        nonlocal max_size, max_witness
        k = len(current)
        poly[k] += 1
        if k > max_size:
            max_size = k
            max_witness = current.copy()
        rem = allowed
        while rem:
            bit = rem & -rem
            v = bit.bit_length() - 1
            rem ^= bit
            if v < start:
                continue
            current.append(v)
            next_allowed = allowed & non_adj_mask[v] & (~((1 << (v + 1)) - 1))
            dfs(v + 1, next_allowed, current)
            current.pop()

    dfs(0, (1 << n) - 1, [])

    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()

    # Double-check witness is genuinely independent
    for i in range(len(max_witness)):
        for j in range(i + 1, len(max_witness)):
            assert A[max_witness[i]][max_witness[j]] == 0

    return {
        "alpha": max_size,
        "max_independent_set_witness": max_witness,
        "num_max_independent_sets": poly[max_size],
        "total_independent_sets": sum(poly),
        "independence_polynomial": poly,
    }


def exact_clique_cover(A: list[list[int]]) -> dict:
    """Exact clique cover number bar_chi(G) = chromatic number chi(Gbar)."""
    Gbar = adj_complement(A)
    n = len(Gbar)
    # Order vertices by decreasing degree in Gbar for fast exact backtracking
    order = sorted(range(n), key=lambda v: -sum(Gbar[v]))
    pos = {v: i for i, v in enumerate(order)}
    nbrs = [[pos[w] for w in range(n) if Gbar[order[i]][w] == 1] for i in range(n)]

    for k in range(1, n + 1):
        color = [-1] * n
        color[0] = 0

        def bt(idx: int, used_max: int) -> bool:
            if idx == n:
                return True
            forbidden = 0
            for w in nbrs[idx]:
                if color[w] != -1:
                    forbidden |= 1 << color[w]
            limit = min(k, used_max + 2)
            for c in range(limit):
                if not (forbidden & (1 << c)):
                    color[idx] = c
                    if bt(idx + 1, max(used_max, c)):
                        return True
                    color[idx] = -1
            return False

        if bt(1, 0):
            cliques: list[list[int]] = [[] for _ in range(k)]
            for idx, c in enumerate(color):
                cliques[c].append(order[idx])
            cliques = [sorted(cl) for cl in cliques]
            # Verify partition into cliques of G
            seen = []
            for cl in cliques:
                for i in range(len(cl)):
                    for j in range(i + 1, len(cl)):
                        assert A[cl[i]][cl[j]] == 1
                seen.extend(cl)
            assert sorted(seen) == list(range(n))
            return {"clique_cover_number": k, "clique_cover_witness": cliques}
    raise RuntimeError("clique cover search failed")


# ---------------------------------------------------------------------------
# Exact co-homomorphism finder & triple verifier
# ---------------------------------------------------------------------------

def verify_cohom(A_G: list[list[int]], A_H: list[list[int]], f: list[int]) -> dict:
    """Verify f : G <= H (i.e. homomorphism Gbar -> Hbar) three equivalent ways."""
    nG = len(A_G)
    nH = len(A_H)
    if len(f) != nG or not all(isinstance(x, int) and 0 <= x < nH for x in f):
        return {"valid": False, "reason": "bad length or image out of range"}

    # Check 1: Direct non-edge preservation
    for u in range(nG):
        for v in range(u + 1, nG):
            if A_G[u][v] == 0:
                if f[u] == f[v]:
                    return {"valid": False, "reason": f"non-edge ({u},{v}) collapsed to {f[u]}"}
                if A_H[f[u]][f[v]] == 1:
                    return {"valid": False, "reason": f"non-edge ({u},{v}) mapped to edge ({f[u]},{f[v]})"}

    # Check 2: Contrapositive (f(u)==f(v) or edge in H => u==v or edge in G)
    for u in range(nG):
        for v in range(u + 1, nG):
            if f[u] == f[v] or A_H[f[u]][f[v]] == 1:
                assert A_G[u][v] == 1

    # Check 3: Explicit homomorphism on complements Gbar -> Hbar
    Gbar = adj_complement(A_G)
    Hbar = adj_complement(A_H)
    for u in range(nG):
        for v in range(nG):
            if Gbar[u][v] == 1:
                assert Hbar[f[u]][f[v]] == 1

    return {
        "valid": True,
        "map": f,
        "image_size": len(set(f)),
        "image_vertices": sorted(set(f)),
        "is_injective": len(set(f)) == nG,
    }


def find_cohom(A_G: list[list[int]], A_H: list[list[int]], fix_zero: int | None = None) -> list[int] | None:
    """Exact backtracking search for a co-homomorphism f : G <= H (Gbar -> Hbar)."""
    nG = len(A_G)
    nH = len(A_H)
    Gbar = adj_complement(A_G)
    Hbar = adj_complement(A_H)

    # Order vertices of G by descending degree in Gbar (most constrained first)
    order = sorted(range(nG), key=lambda u: (-sum(Gbar[u]), u))
    if fix_zero is not None:
        order.remove(0)
        order.insert(0, 0)
    pos = {u: i for i, u in enumerate(order)}
    g_prev = [[pos[w] for w in range(nG) if Gbar[order[i]][w] == 1 and pos[w] < i] for i in range(nG)]
    h_nbr_mask = [0] * nH
    for a in range(nH):
        m = 0
        for b in range(nH):
            if Hbar[a][b] == 1:
                m |= 1 << b
        h_nbr_mask[a] = m
    h_deg = [sum(Hbar[a]) for a in range(nH)]
    g_deg = [sum(Gbar[order[i]]) for i in range(nG)]

    assigned = [-1] * nG
    all_mask = (1 << nH) - 1

    # Quick necessary condition: if Gbar has an edge, Hbar must have an edge
    # and max degree check isn't valid (non-injective!), only clique number / colorability.
    def bt(idx: int) -> bool:
        if idx == nG:
            return True
        if idx == 0 and fix_zero is not None:
            cand_mask = 1 << fix_zero
        else:
            cand_mask = all_mask
            for pw in g_prev[idx]:
                cand_mask &= h_nbr_mask[assigned[pw]]
                if cand_mask == 0:
                    return False
        # Require vertex image to have at least one neighbor if Gbar vertex has degree > 0
        need_nbr = g_deg[idx] > 0
        m = cand_mask
        while m:
            bit = m & -m
            v = bit.bit_length() - 1
            m ^= bit
            if need_nbr and h_deg[v] == 0:
                continue
            assigned[idx] = v
            if bt(idx + 1):
                return True
        assigned[idx] = -1
        return False

    if not bt(0):
        return None
    f = [0] * nG
    for i, u in enumerate(order):
        f[u] = assigned[i]
    assert verify_cohom(A_G, A_H, f)["valid"]
    return f


def compose_cohom(f: list[int], g: list[int]) -> list[int]:
    """Return g o f : G -> K given f : G -> H and g : H -> K."""
    return [g[x] for x in f]


# ---------------------------------------------------------------------------
# Exact rational PSD certificates (Fraction LDL^T) for small/structured graphs
# ---------------------------------------------------------------------------

def exact_fraction_psd_check(M: list[list[Fraction]]) -> dict:
    """Exact pivot LDL^T check over Q proving M is positive semidefinite."""
    n = len(M)
    A = [[M[i][j] for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            assert A[i][j] == A[j][i], "matrix not symmetric"
    pivots: list[Fraction] = []
    remaining = list(range(n))
    while remaining:
        # Look for a nonzero diagonal entry
        diag_nz = [i for i in remaining if A[i][i] != 0]
        if not diag_nz:
            # All remaining diagonals are 0; PSD iff all remaining off-diagonals are 0
            for i in remaining:
                for j in remaining:
                    if A[i][j] != 0:
                        return {"psd": False, "reason": f"zero diag with nonzero off-diag ({i},{j})={A[i][j]}"}
            break
        p = diag_nz[0]
        d = A[p][p]
        if d < 0:
            return {"psd": False, "reason": f"negative pivot {d} at {p}"}
        pivots.append(d)
        remaining.remove(p)
        for i in remaining:
            factor = A[i][p] / d
            for j in remaining:
                A[i][j] -= factor * A[p][j]
    return {
        "psd": True,
        "rank": len(pivots),
        "nullity": n - len(pivots),
        "pivots": [str(p) for p in pivots],
    }


def verify_exact_rational_lovasz_cert(
    name: str,
    A: list[list[int]],
    t_exact: Fraction,
    B_exact: list[list[Fraction]],
    Z_exact: list[list[Fraction]],
) -> dict:
    """Verify primal B and dual Z certificates over exact Q (zero rounding error)."""
    n = len(A)
    # Primal: B >= 0, Tr(B) = 1, B_ij = 0 on E(G), 1^T B 1 = t_exact
    tr_B = sum(B_exact[i][i] for i in range(n))
    assert tr_B == 1, f"{name}: Tr(B) = {tr_B} != 1"
    ones_B_ones = sum(B_exact[i][j] for i in range(n) for j in range(n))
    assert ones_B_ones == t_exact, f"{name}: 1^T B 1 = {ones_B_ones} != {t_exact}"
    for i in range(n):
        for j in range(n):
            assert B_exact[i][j] == B_exact[j][i]
            if A[i][j] == 1:
                assert B_exact[i][j] == 0, f"{name}: B[{i},{j}] != 0 on edge"
    b_psd = exact_fraction_psd_check(B_exact)
    assert b_psd["psd"], f"{name}: B not PSD: {b_psd}"

    # Dual: Z >= 0, Z_ii = t - 1, Z_ij = -1 for non-edges i != j
    for i in range(n):
        assert Z_exact[i][i] == t_exact - 1, f"{name}: Z[{i},{i}] != t-1"
        for j in range(n):
            assert Z_exact[i][j] == Z_exact[j][i]
            if i != j and A[i][j] == 0:
                assert Z_exact[i][j] == -1, f"{name}: Z[{i},{j}] != -1 on non-edge"
    z_psd = exact_fraction_psd_check(Z_exact)
    assert z_psd["psd"], f"{name}: Z not PSD: {z_psd}"

    # Exact complementary slackness: Tr(B Z) == 0
    comp = sum(B_exact[i][j] * Z_exact[i][j] for i in range(n) for j in range(n))
    assert comp == 0, f"{name}: Tr(BZ) = {comp} != 0"

    return {
        "vartheta_exact": str(t_exact),
        "vartheta_float": float(t_exact),
        "primal_rank": b_psd["rank"],
        "dual_rank": z_psd["rank"],
        "complementary_slackness_Tr_BZ": str(comp),
        "exact_Q_verified": True,
    }


def build_rational_cert_from_clique_cover(
    A: list[list[int]], cliques: list[list[int]], max_ind_set: list[int]
) -> tuple[Fraction, list[list[Fraction]], list[list[Fraction]]]:
    """For graphs with alpha(G) = bar_chi(G) = k, build exact Q primal B and dual Z."""
    n = len(A)
    k = len(cliques)
    assert len(max_ind_set) == k
    t = Fraction(k, 1)
    # Primal: B = (1/k) 1_I 1_I^T
    Iset = set(max_ind_set)
    B = [[Fraction(1, k) if (i in Iset and j in Iset) else Fraction(0, 1) for j in range(n)] for i in range(n)]
    # Dual: Z = k * sum_c 1_c 1_c^T - J_n  (PSD by Cauchy-Schwarz; diag = k-1; cross = -1)
    cid = [-1] * n
    for idx, cl in enumerate(cliques):
        for v in cl:
            cid[v] = idx
    Z = [[Fraction(k - 1, 1) if cid[i] == cid[j] else Fraction(-1, 1) for j in range(n)] for i in range(n)]
    return t, B, Z


def build_rational_cert_pet(A_pet: list[list[int]]) -> tuple[Fraction, list[list[Fraction]], list[list[Fraction]]]:
    """Exact Q certificate proving vartheta(Pet) = 4."""
    n = len(A_pet)
    A_bar = adj_complement(A_pet)
    t = Fraction(4, 1)
    # B = (1/10) I + (1/20) A_bar  (eigs on Pet spectra 3,1,-2: 4/10, 0, 3/20)
    B = [
        [Fraction(1, 10) if i == j else (Fraction(1, 20) if A_bar[i][j] == 1 else Fraction(0, 1)) for j in range(n)]
        for i in range(n)
    ]
    # Z = 3 I - A_bar + A_pet  (eigs: 0 mult 1, 6 mult 5, 0 mult 4)
    Z = [
        [
            Fraction(3, 1)
            if i == j
            else (Fraction(-1, 1) if A_bar[i][j] == 1 else Fraction(1, 1))
            for j in range(n)
        ]
        for i in range(n)
    ]
    return t, B, Z


def build_rational_cert_petbar(A_petbar: list[list[int]]) -> tuple[Fraction, list[list[Fraction]], list[list[Fraction]]]:
    """Exact Q certificate proving vartheta(Petbar) = 5/2."""
    n = len(A_petbar)
    A_pet = adj_complement(A_petbar)
    t = Fraction(5, 2)
    # B = (1/10) I + (1/20) A_pet  (eigs on Pet spectra 3,1,-2: 1/4, 3/20, 0)
    B = [
        [Fraction(1, 10) if i == j else (Fraction(1, 20) if A_pet[i][j] == 1 else Fraction(0, 1)) for j in range(n)]
        for i in range(n)
    ]
    # Z = (3/2) I - A_pet + (1/4) A_petbar  (eigs: 0 mult 1, 0 mult 5, 15/4 mult 4)
    Z = [
        [
            Fraction(3, 2)
            if i == j
            else (Fraction(-1, 1) if A_pet[i][j] == 1 else Fraction(1, 4))
            for j in range(n)
        ]
        for i in range(n)
    ]
    return t, B, Z


def exact_analytic_vartheta(name: str) -> tuple[float, str]:
    """Exact closed-form Lovasz vartheta for reference comparison."""
    exact_map = {
        "K_2": (1.0, "1 (complete / perfect)"),
        "Kbar_2": (2.0, "2 (edgeless)"),
        "Kbar_3": (3.0, "3 (edgeless)"),
        "Kbar_4": (4.0, "4 (edgeless)"),
        "P_3": (2.0, "2 (bipartite / perfect)"),
        "C_4": (2.0, "2 (bipartite / perfect)"),
        "P_6": (3.0, "3 (bipartite / perfect)"),
        "C_5": (math.sqrt(5.0), "sqrt(5)"),
        "C_7": (7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0)), "7*cos(pi/7)/(1+cos(pi/7))"),
        "Cbar_7": (1.0 + 1.0 / math.cos(math.pi / 7.0), "1 + sec(pi/7)"),
        "C_9": (9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)), "9*cos(pi/9)/(1+cos(pi/9))"),
        "Cbar_9": (1.0 + 1.0 / math.cos(math.pi / 9.0), "1 + sec(pi/9)"),
        "C_13": (13.0 * math.cos(math.pi / 13.0) / (1.0 + math.cos(math.pi / 13.0)), "13*cos(pi/13)/(1+cos(pi/13))"),
        "Pet": (4.0, "4 (strongly regular (10,3,0,1))"),
        "Petbar": (2.5, "5/2 (strongly regular (10,6,3,4))"),
    }
    return exact_map[name]


# ---------------------------------------------------------------------------
# Primal & Dual Lovasz vartheta SDP via CLARABEL (+ SCS cross-check)
# ---------------------------------------------------------------------------

def solve_lovasz_sdp_pair_clean(A: list[list[int]]) -> dict:
    """Solve primal Lovasz vartheta SDP via CLARABEL and extract its dual certificate Z*.

    Primal: max 1^T B 1  s.t.  B >> 0, Tr(B) = 1, B_ij = 0 on E(G).
    Dual multiplier Z* of (B >> 0) satisfies:
      Z* >> 0, Z*_ii = t* - 1, Z*_ij = -1 for non-edges i != j,
      t* = vartheta(G) >= 1^T B 1.
    Cross-checked independently against both primal and dual SCS solves.
    """
    n = len(A)
    ones = np.ones((n, 1), dtype=float)
    edge_pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i][j] == 1]
    non_edge_pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i][j] == 0]

    B = cp.Variable((n, n), symmetric=True)
    p_constraints = [B >> 0, cp.trace(B) == 1.0]
    for i, j in edge_pairs:
        p_constraints.append(B[i, j] == 0.0)
    primal_prob = cp.Problem(cp.Maximize(cp.sum(B)), p_constraints)

    primal_prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=1e-10,
        tol_gap_rel=1e-10,
        tol_feas=1e-10,
        max_iter=200,
    )
    status_p_cl = str(primal_prob.status)
    B_cl = np.array(B.value, dtype=float)
    B_cl = 0.5 * (B_cl + B_cl.T)
    val_p_cl = float((ones.T @ B_cl @ ones).item())
    min_eig_B_cl = float(np.linalg.eigvalsh(B_cl)[0])
    eq_res_p = max(
        [abs(float(np.trace(B_cl)) - 1.0)] + [abs(float(B_cl[i, j])) for i, j in edge_pairs]
    )

    # Extract certified dual matrix Z* directly from the PSD cone multiplier
    Z_cl = np.array(p_constraints[0].dual_value, dtype=float)
    Z_cl = 0.5 * (Z_cl + Z_cl.T)
    val_d_cl = float(np.mean(np.diag(Z_cl)) + 1.0)
    min_eig_Z_cl = float(np.linalg.eigvalsh(Z_cl)[0])
    eq_res_d = max(
        [abs(float(Z_cl[i, i]) - (val_d_cl - 1.0)) for i in range(n)]
        + [abs(float(Z_cl[i, j]) + 1.0) for i, j in non_edge_pairs]
    )

    gap_cl = abs(val_d_cl - val_p_cl)
    eq_res_max = max(eq_res_p, eq_res_d)
    comp_slack = abs(float(np.sum(B_cl * Z_cl)))

    # Assert Gate v8 CLARABEL receipt thresholds
    assert status_p_cl == "optimal", status_p_cl
    assert min_eig_B_cl >= -1e-9, min_eig_B_cl
    assert min_eig_Z_cl >= -1e-9, min_eig_Z_cl
    assert eq_res_max <= 1e-8, eq_res_max
    assert gap_cl <= 1e-7, gap_cl

    # Independent cross-check with SCS (both primal and explicit dual formulations)
    primal_prob.solve(solver=cp.SCS, eps=1e-9, max_iters=50000)
    val_p_scs = float(primal_prob.value)
    status_p_scs = str(primal_prob.status)

    t_var = cp.Variable()
    Z_var = cp.Variable((n, n), symmetric=True)
    d_constraints = [Z_var >> 0]
    for i in range(n):
        d_constraints.append(Z_var[i, i] == t_var - 1.0)
    for i, j in non_edge_pairs:
        d_constraints.append(Z_var[i, j] == -1.0)
    dual_prob = cp.Problem(cp.Minimize(t_var), d_constraints)
    dual_prob.solve(solver=cp.SCS, eps=1e-9, max_iters=50000)
    val_d_scs = float(dual_prob.value)
    status_d_scs = str(dual_prob.status)
    scs_diff = max(abs(val_p_scs - val_p_cl), abs(val_d_scs - val_d_cl))

    return {
        "clarabel_primal": val_p_cl,
        "clarabel_dual": val_d_cl,
        "clarabel_status": status_p_cl,
        "min_primal_eig": min_eig_B_cl,
        "min_dual_eig": min_eig_Z_cl,
        "max_eq_residual_primal": eq_res_p,
        "max_eq_residual_dual": eq_res_d,
        "max_eq_residual": eq_res_max,
        "duality_gap": gap_cl,
        "complementary_slackness": comp_slack,
        "scs_primal": val_p_scs,
        "scs_primal_status": status_p_scs,
        "scs_dual": val_d_scs,
        "scs_dual_status": status_d_scs,
        "clarabel_vs_scs_max_diff": scs_diff,
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": status_p_cl,
            "min_dual_eig": min_eig_Z_cl,
            "max_eq_residual": eq_res_max,
            "duality_gap": gap_cl,
        },
    }


def main() -> None:
    t0 = time.monotonic()

    A_pet, pet_verts = adj_kneser_5_2()
    A_pet_std = adj_petersen_standard()
    pet_iso = find_isomorphism(A_pet, A_pet_std)
    assert pet_iso is not None, "KG(5,2) must be isomorphic to pentagon+star Petersen"

    graphs: dict[str, list[list[int]]] = {
        "K_2": adj_complete(2),
        "Kbar_2": adj_edgeless(2),
        "Kbar_3": adj_edgeless(3),
        "Kbar_4": adj_edgeless(4),
        "P_3": adj_path(3),
        "C_4": adj_cycle(4),
        "P_6": adj_path(6),
        "C_5": adj_cycle(5),
        "C_7": adj_cycle(7),
        "Cbar_7": adj_complement(adj_cycle(7)),
        "C_9": adj_cycle(9),
        "Cbar_9": adj_complement(adj_cycle(9)),
        "C_13": adj_cycle(13),
        "Pet": A_pet,
        "Petbar": adj_complement(A_pet),
    }

    primary_graphs = ["K_2", "P_3", "C_4", "P_6", "Cbar_9", "Pet", "Petbar"]
    graph_records: dict[str, dict] = {}
    worst_min_dual_eig = float("inf")
    worst_eq_residual = 0.0
    worst_duality_gap = 0.0
    worst_analytic_err = 0.0
    worst_scs_diff = 0.0

    for name, A in graphs.items():
        stats = verify_adj_matrix(A, name)
        ind = exact_independence_data(A)
        cc = exact_clique_cover(A)
        vt = is_vertex_transitive(A)
        sdp = solve_lovasz_sdp_pair_clean(A)
        exact_val, exact_formula = exact_analytic_vartheta(name)
        analytic_err = max(abs(sdp["clarabel_primal"] - exact_val), abs(sdp["clarabel_dual"] - exact_val))
        assert analytic_err <= 1e-8, f"{name}: analytic err {analytic_err}"

        worst_min_dual_eig = min(worst_min_dual_eig, sdp["min_dual_eig"])
        worst_eq_residual = max(worst_eq_residual, sdp["max_eq_residual"])
        worst_duality_gap = max(worst_duality_gap, sdp["duality_gap"])
        worst_analytic_err = max(worst_analytic_err, analytic_err)
        worst_scs_diff = max(worst_scs_diff, sdp["clarabel_vs_scs_max_diff"])

        # Exact Q certificate where available (perfect graphs + Pet + Petbar)
        exact_q_cert = None
        if ind["alpha"] == cc["clique_cover_number"]:
            t_q, B_q, Z_q = build_rational_cert_from_clique_cover(
                A, cc["clique_cover_witness"], ind["max_independent_set_witness"]
            )
            exact_q_cert = verify_exact_rational_lovasz_cert(name, A, t_q, B_q, Z_q)
        elif name == "Pet":
            t_q, B_q, Z_q = build_rational_cert_pet(A)
            exact_q_cert = verify_exact_rational_lovasz_cert(name, A, t_q, B_q, Z_q)
        elif name == "Petbar":
            t_q, B_q, Z_q = build_rational_cert_petbar(A)
            exact_q_cert = verify_exact_rational_lovasz_cert(name, A, t_q, B_q, Z_q)

        # Eigenvalues of adjacency matrix (verify SRG spectra for Pet/Petbar)
        eigs = sorted([round(float(x), 12) for x in np.linalg.eigvalsh(np.array(A, dtype=float))])

        rec = {
            "is_primary_assigned": name in primary_graphs,
            "stats": stats,
            "is_vertex_transitive": vt,
            "adjacency_matrix": A,
            "edges": edge_list(A),
            "independence": ind,
            "omega": exact_independence_data(adj_complement(A))["alpha"],
            "clique_cover": cc,
            "adjacency_eigenvalues": eigs,
            "vartheta_exact_formula": exact_formula,
            "vartheta_exact_float": exact_val,
            "vartheta_clarabel_vs_analytic_err": analytic_err,
            "vartheta_sdp": sdp,
            "exact_Q_certificate": exact_q_cert,
        }
        if name == "Pet":
            rec["vertex_labels_KG_5_2"] = [list(v) for v in pet_verts]
            rec["isomorphism_KG_5_2_to_standard_pentagon_star"] = pet_iso
        if name == "Petbar":
            rec["vertex_labels_J_5_2"] = [list(v) for v in pet_verts]
        graph_records[name] = rec

    # -----------------------------------------------------------------------
    # Explicit co-homomorphism maps (verified 3 ways) + non-existence checks
    # -----------------------------------------------------------------------
    explicit_candidates: list[tuple[str, str, list[int], str]] = [
        # All 10 Gate v8 required co-homomorphisms
        ("K_2", "Cbar_9", [0, 1], "Gate v8 required (vacuous: K_2 has no non-edges)"),
        ("Cbar_9", "Cbar_7", [0, 1, 2, 3, 4, 5, 6, 0, 1], "Gate v8 required (homomorphism C_9 -> C_7)"),
        ("Cbar_7", "C_5", [0, 1, 2, 3, 4, 0, 1], "Gate v8 required (homomorphism C_7 -> C_5)"),
        ("C_5", "C_7", [0, 1, 2, 3, 4], "Gate v8 required (homomorphism Cbar_5 -> Cbar_7; check)"),
        ("C_7", "C_9", [0, 1, 2, 3, 4, 5, 6], "Gate v8 required (homomorphism Cbar_7 -> Cbar_9; check)"),
        ("C_7", "Pet", [0, 1, 2, 3, 4, 5, 6], "Gate v8 required (computed if invalid)"),
        ("P_3", "Kbar_2", [0, 0, 1], "Gate v8 required"),
        ("C_4", "Kbar_2", [0, 0, 1, 1], "Gate v8 required"),
        ("P_6", "Kbar_3", [0, 0, 1, 1, 2, 2], "Gate v8 required (P_6 <= Kbar_3)"),
        ("P_6", "C_7", [0, 0, 2, 2, 4, 4], "Gate v8 required (P_6 <= Kbar_3 <= C_7)"),
        # Reverse maps establishing exact equivalences (incl. P_6 <=> Kbar_3)
        ("Kbar_3", "P_6", [0, 2, 4], "Completes P_6 <=> Kbar_3 (exact MIS {0,2,4})"),
        ("Kbar_2", "P_3", [0, 2], "Completes P_3 <=> Kbar_2 (exact MIS {0,2})"),
        ("Kbar_2", "C_4", [0, 2], "Completes C_4 <=> Kbar_2 (exact MIS {0,2})"),
        ("Kbar_2", "Cbar_9", [0, 2], "Lower anchor Kbar_2 <= Cbar_9"),
        ("Kbar_2", "Petbar", [0, 1], "Lower anchor Kbar_2 <= Petbar"),
        ("Kbar_4", "Pet", [0, 1, 2, 3], "Lower anchor Kbar_4 <= Pet (star at element 0)"),
        ("Kbar_3", "C_7", [0, 2, 4], "Lower anchor Kbar_3 <= C_7"),
        ("K_2", "Kbar_2", [0, 0], "K_2 <= Kbar_2 (in fact K_2 <=> K_1)"),
        # Cross-graph poset refinements involving Pet / Petbar / Cbar_9 / C_5 / C_7
        ("C_5", "Petbar", [0, 1, 2, 3, 4], "Computed via backtracking if placeholder fails"),
        ("Cbar_9", "Petbar", [0, 1, 2, 3, 4, 5, 6, 7, 8], "Computed via backtracking if placeholder fails"),
        ("C_5", "Pet", [0, 1, 2, 3, 4], "Computed via backtracking if placeholder fails"),
    ]

    cohom_verified: dict[str, dict] = {}
    for g_name, h_name, trial, note in explicit_candidates:
        A_G = graphs[g_name]
        A_H = graphs[h_name]
        res = verify_cohom(A_G, A_H, trial)
        if not res["valid"]:
            found = find_cohom(A_G, A_H)
            assert found is not None, f"Expected co-hom {g_name} <= {h_name} to exist!"
            res = verify_cohom(A_G, A_H, found)
            assert res["valid"]
            source = "exact_backtracking"
        else:
            source = "explicit_closed_form"
        # Check vartheta monotonicity on every verified co-hom
        th_G = graph_records[g_name]["vartheta_exact_float"]
        th_H = graph_records[h_name]["vartheta_exact_float"]
        assert th_G <= th_H + 1e-12, f"vartheta monotonicity failed: {g_name} ({th_G}) > {h_name} ({th_H})"
        # Check alpha monotonicity
        assert graph_records[g_name]["independence"]["alpha"] <= graph_records[h_name]["independence"]["alpha"]
        key = f"{g_name} <= {h_name}"
        cohom_verified[key] = {
            "from": g_name,
            "to": h_name,
            "map": res["map"],
            "image_size": res["image_size"],
            "image_vertices": res["image_vertices"],
            "is_injective": res["is_injective"],
            "source": source,
            "note": note,
            "vartheta_from": th_G,
            "vartheta_to": th_H,
            "vartheta_gap": th_H - th_G,
            "alpha_from": graph_records[g_name]["independence"]["alpha"],
            "alpha_to": graph_records[h_name]["independence"]["alpha"],
        }

    # Explicit second witnesses mentioned in §7 E1_v7 for completeness
    alt_maps = {
        "P_6 <= Kbar_3 (alt)": ("P_6", "Kbar_3", [0, 0, 2, 2, 1, 1]),
        "P_6 <= C_7 (alt)": ("P_6", "C_7", [0, 0, 4, 4, 2, 2]),
        "Kbar_3 <= P_6 (alt)": ("Kbar_3", "P_6", [1, 3, 5]),
        "K_2 <= Cbar_9 (constant)": ("K_2", "Cbar_9", [0, 0]),
    }
    alt_verified = {}
    for label, (g_name, h_name, f) in alt_maps.items():
        v = verify_cohom(graphs[g_name], graphs[h_name], f)
        assert v["valid"], f"Alt map failed: {label}"
        alt_verified[label] = v

    # Explicit composition checks
    compositions = {
        "P_6 -> Kbar_3 -> C_7": {
            "composed_map": compose_cohom(
                cohom_verified["P_6 <= Kbar_3"]["map"], cohom_verified["Kbar_3 <= C_7"]["map"]
            ),
            "matches_P6_le_C7": verify_cohom(
                graphs["P_6"],
                graphs["C_7"],
                compose_cohom(cohom_verified["P_6 <= Kbar_3"]["map"], cohom_verified["Kbar_3 <= C_7"]["map"]),
            )["valid"],
        },
        "Cbar_9 -> Cbar_7 -> C_5": {
            "composed_map": compose_cohom(
                cohom_verified["Cbar_9 <= Cbar_7"]["map"], cohom_verified["Cbar_7 <= C_5"]["map"]
            ),
            "valid": verify_cohom(
                graphs["Cbar_9"],
                graphs["C_5"],
                compose_cohom(cohom_verified["Cbar_9 <= Cbar_7"]["map"], cohom_verified["Cbar_7 <= C_5"]["map"]),
            )["valid"],
        },
        "Cbar_9 -> Cbar_7 -> C_5 -> Petbar": {
            "composed_map": compose_cohom(
                compose_cohom(
                    cohom_verified["Cbar_9 <= Cbar_7"]["map"], cohom_verified["Cbar_7 <= C_5"]["map"]
                ),
                cohom_verified["C_5 <= Petbar"]["map"],
            ),
            "valid": verify_cohom(
                graphs["Cbar_9"],
                graphs["Petbar"],
                compose_cohom(
                    compose_cohom(
                        cohom_verified["Cbar_9 <= Cbar_7"]["map"], cohom_verified["Cbar_7 <= C_5"]["map"]
                    ),
                    cohom_verified["C_5 <= Petbar"]["map"],
                ),
            )["valid"],
        },
        "P_6 -> Kbar_3 -> P_6 (retraction onto MIS)": {
            "composed_map": compose_cohom(
                cohom_verified["P_6 <= Kbar_3"]["map"], cohom_verified["Kbar_3 <= P_6"]["map"]
            ),
            "valid": verify_cohom(
                graphs["P_6"],
                graphs["P_6"],
                compose_cohom(cohom_verified["P_6 <= Kbar_3"]["map"], cohom_verified["Kbar_3 <= P_6"]["map"]),
            )["valid"],
        },
    }
    assert all(
        v.get("valid", v.get("matches_P6_le_C7", False)) for v in compositions.values()
    )

    # Exact non-existence checks (strictness of the co-homomorphism poset)
    non_exist_pairs = [
        ("Cbar_7", "Cbar_9", "odd girth 7 < 9 prevents C_7 -> C_9"),
        ("C_5", "Cbar_7", "vartheta(C_5)=sqrt(5) > vartheta(Cbar_7)"),
        ("C_7", "C_5", "alpha(C_7)=3 > alpha(C_5)=2"),
        ("Pet", "C_7", "alpha(Pet)=4 > alpha(C_7)=3"),
        ("Petbar", "C_5", "vartheta(Petbar)=2.5 > sqrt(5)"),
        ("C_7", "Petbar", "alpha(C_7)=3 > alpha(Petbar)=2"),
        ("P_6", "Cbar_9", "alpha(P_6)=3 > alpha(Cbar_9)=2"),
        ("P_6", "Petbar", "alpha(P_6)=3 > alpha(Petbar)=2"),
        ("C_9", "Pet", "vartheta(C_9)=4.360090 > vartheta(Pet)=4"),
        ("Cbar_9", "Kbar_2", "chi(C_9)=3 > 2"),
        ("C_7", "Kbar_3", "chi(Cbar_7)=4 > 3"),
    ]
    non_existence: dict[str, dict] = {}
    for g_name, h_name, reason in non_exist_pairs:
        res = find_cohom(graphs[g_name], graphs[h_name])
        assert res is None, f"Unexpected co-hom {g_name} <= {h_name}: {res}"
        non_existence[f"{g_name} </= {h_name}"] = {
            "exists": False,
            "verified_by": "exact_backtracking_exhaustion",
            "reason": reason,
        }

    # Exact complement duality & Petbar pinch summary
    duality_checks = {}
    for a, b, n in [("C_5", "C_5", 5), ("C_7", "Cbar_7", 7), ("C_9", "Cbar_9", 9), ("Pet", "Petbar", 10)]:
        ta = graph_records[a]["vartheta_sdp"]["clarabel_dual"]
        tb = graph_records[b]["vartheta_sdp"]["clarabel_dual"]
        prod = ta * tb
        assert abs(prod - n) <= 1e-8
        duality_checks[f"{a} * {b} = {n}"] = {
            "vartheta_a": ta,
            "vartheta_b": tb,
            "product": prod,
            "target_n": n,
            "abs_err": abs(prod - n),
        }

    # Check K_2 <=> K_1 equivalence explicitly
    k2_k1_note = {
        "K_2_edges": [[0, 1]],
        "K_2_non_edges": [],
        "K_2_to_K_1": [0, 0],
        "K_1_to_K_2": [0],
        "forced_phi_K_2": 1.0,
        "reason": "K_2 has zero non-edges, so K_2 <= K_1 vacuously; K_1 <= K_2 trivially; hence phi(K_2)=1 for every Vrana spectral point.",
    }

    # Forced values for P_3, C_4, P_6 from equivalence classes
    forced_values = {
        "K_2": {"equiv": "K_1", "forced_phi": 1, "cohom_pair": ["K_2 <= Kbar_2 (and K_1)", "alpha(K_2)=1"]},
        "P_3": {"equiv": "Kbar_2", "forced_phi": 2, "cohom_pair": ["P_3 <= Kbar_2", "Kbar_2 <= P_3"]},
        "C_4": {"equiv": "Kbar_2", "forced_phi": 2, "cohom_pair": ["C_4 <= Kbar_2", "Kbar_2 <= C_4"]},
        "P_6": {"equiv": "Kbar_3", "forced_phi": 3, "cohom_pair": ["P_6 <= Kbar_3", "Kbar_3 <= P_6"]},
    }

    elapsed = time.monotonic() - t0
    output = {
        "agent": "r2_p4_w19",
        "pod": "pod4_witness",
        "title": "Exact Gate v8 graph library, independence numbers, co-homomorphisms, and CLARABEL Lovasz vartheta",
        "primary_graphs": primary_graphs,
        "all_graphs_count": len(graphs),
        "runtime_seconds": round(elapsed, 4),
        "global_sdp_summary": {
            "solver": "CLARABEL",
            "cross_check_solver": "SCS",
            "graphs_solved": len(graphs),
            "all_optimal": True,
            "worst_min_dual_eig": worst_min_dual_eig,
            "worst_max_eq_residual": worst_eq_residual,
            "worst_duality_gap": worst_duality_gap,
            "worst_clarabel_vs_analytic_err": worst_analytic_err,
            "worst_clarabel_vs_scs_diff": worst_scs_diff,
            "gate_v8_thresholds": {
                "min_dual_eig": ">= -1e-9",
                "max_eq_residual": "<= 1e-8",
                "duality_gap": "<= 1e-7",
            },
            "exact_Q_certified_graphs": [
                k for k, v in graph_records.items() if v["exact_Q_certificate"] is not None
            ],
        },
        "forced_spectral_values": forced_values,
        "k2_k1_equivalence": k2_k1_note,
        "cohomomorphisms_verified": cohom_verified,
        "alternate_cohomomorphisms": alt_verified,
        "compositions_verified": compositions,
        "cohomomorphism_non_existence": non_existence,
        "complement_duality_vartheta": duality_checks,
        "petbar_summary": {
            "complement_duality_product": graph_records["Pet"]["vartheta_exact_float"]
            * graph_records["Petbar"]["vartheta_exact_float"],
            "alpha_Pet_times_alpha_Petbar": graph_records["Pet"]["independence"]["alpha"]
            * graph_records["Petbar"]["independence"]["alpha"],
            "bar_chi_f_Petbar_note": "bar_chi_f(Petbar) = 10/4 = 5/2 = vartheta(Petbar) (tight)",
            "vartheta_Pet": graph_records["Pet"]["vartheta_exact_float"],
            "vartheta_Petbar": graph_records["Petbar"]["vartheta_exact_float"],
            "alpha_Pet": graph_records["Pet"]["independence"]["alpha"],
            "alpha_Petbar": graph_records["Petbar"]["independence"]["alpha"],
            "bar_chi_Pet": graph_records["Pet"]["clique_cover"]["clique_cover_number"],
            "bar_chi_Petbar": graph_records["Petbar"]["clique_cover"]["clique_cover_number"],
        },
        "graphs": graph_records,
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")

    # Concise stdout summary
    print(f"Wrote {out_path} in {elapsed:.3f}s")
    print(f"Graphs verified: {len(graphs)} ({len(primary_graphs)} primary + {len(graphs)-len(primary_graphs)} Gate v8 companions)")
    print(f"Co-homs verified: {len(cohom_verified)} (+{len(alt_verified)} alts, {len(compositions)} compositions, {len(non_existence)} non-existence proofs)")
    print(f"Worst CLARABEL: min_dual_eig={worst_min_dual_eig:.3e}, max_eq_res={worst_eq_residual:.3e}, gap={worst_duality_gap:.3e}")
    print(f"Worst vs analytic={worst_analytic_err:.3e}, vs SCS={worst_scs_diff:.3e}")
    for name in primary_graphs + ["C_5", "C_7", "Cbar_7", "C_9", "C_13"]:
        r = graph_records[name]
        s = r["vartheta_sdp"]
        qflag = " [Q-cert]" if r["exact_Q_certificate"] is not None else ""
        print(
            f"  {name:6s} n={r['stats']['n']:2d} m={r['stats']['m']:2d} "
            f"alpha={r['independence']['alpha']} omega={r['omega']} "
            f"chi_bar={r['clique_cover']['clique_cover_number']} "
            f"th_CL={s['clarabel_dual']:.12f} exact={r['vartheta_exact_float']:.12f} "
            f"err={r['vartheta_clarabel_vs_analytic_err']:.2e}{qflag}"
        )


if __name__ == "__main__":
    main()
