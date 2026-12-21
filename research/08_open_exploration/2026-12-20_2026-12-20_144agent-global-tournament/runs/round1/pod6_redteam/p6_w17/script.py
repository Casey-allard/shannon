#!/usr/bin/env python3
"""Species 2 adversarial audit protocol: co-homomorphism & monotonicity.

Verifies any Species 2 functional phi on the exact co-homomorphism preorder:
    G <= H  <=>  exists graph homomorphism phi : Gbar -> Hbar
equivalently, distinct non-adjacent vertices of G map to distinct non-adjacent
vertices of H. Every Vrana spectral point (and Theta itself) satisfies:
    - Validity:       phi(G) >= alpha(G)
    - Normalization:  phi(K_1) = phi(K_2) = 1, phi(Kbar_m) = m
    - Monotonicity:   G <= H  =>  phi(G) <= phi(H)
    - Equivalence:    G <= H and H <= G  =>  phi(G) = phi(H)

Core requested poset:   {K2, P6, C5, C7, Cbar7, C9, Pet}
Extended anchor poset:  {K1, K2, Kbar_2, Kbar_3, Kbar_4, P3, C4, P4, P6, C5, C7, Cbar7, C9, Pet}

Usage:
  Default (build exact preorder + run full adversarial self-test suite):
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

  Audit any external Species 2 values JSON (either {graph: val} or {"values": {...}}):
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py \
      --audit-json candidate_values.json [--json-out report.json]

  Audit a tournament candidate manifest.json (runs its evaluator with 60s timeout):
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py \
      --audit-manifest manifest.json [--json-out report.json]
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import subprocess
import sys
import time
from collections import deque
from fractions import Fraction
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353
STRICT_MARGIN = 1e-9

CORE_GRAPHS = ("K2", "P6", "C5", "C7", "Cbar7", "C9", "Pet")
EXTENDED_GRAPHS = (
    "K1",
    "K2",
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P3",
    "C4",
    "P4",
    "P6",
    "C5",
    "C7",
    "Cbar7",
    "C9",
    "Pet",
)
# Also include complements of the remaining core graphs in a supplemental probe
# (not required of external Species 2 candidates unless present).
SUPPLEMENTAL_GRAPHS = ("Cbar5", "Cbar9", "Petbar")


# ---------------------------------------------------------------------------
# Graph constructors
# ---------------------------------------------------------------------------

def empty_graph(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=int)


def complete_graph(n: int) -> np.ndarray:
    A = np.ones((n, n), dtype=int)
    np.fill_diagonal(A, 0)
    return A


def path_graph(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def cycle_graph(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i - 1) % n] = A[i, (i + 1) % n] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = len(A)
    return 1 - A - np.eye(n, dtype=int)


def petersen_graph() -> np.ndarray:
    """Canonical Petersen graph = Kneser graph K(5, 2)."""
    verts = list(itertools.combinations(range(5), 2))
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        si = set(verts[i])
        for j in range(i + 1, n):
            if si.isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def build_graphs() -> dict[str, np.ndarray]:
    C5 = cycle_graph(5)
    C7 = cycle_graph(7)
    C9 = cycle_graph(9)
    Pet = petersen_graph()
    return {
        "K1": empty_graph(1),
        "K2": complete_graph(2),
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "P3": path_graph(3),
        "C4": cycle_graph(4),
        "P4": path_graph(4),
        "P6": path_graph(6),
        "C5": C5,
        "C7": C7,
        "Cbar7": complement(C7),
        "C9": C9,
        "Pet": Pet,
        "Cbar5": complement(C5),
        "Cbar9": complement(C9),
        "Petbar": complement(Pet),
    }


def graph_stats(A: np.ndarray) -> dict[str, Any]:
    n = len(A)
    m = int(A.sum() // 2)
    degs = sorted(int(r.sum()) for r in A)
    return {"n": n, "m": m, "min_deg": degs[0] if degs else 0, "max_deg": degs[-1] if degs else 0}


# ---------------------------------------------------------------------------
# Exact graph invariants (independence number, odd girth, chromatic number)
# ---------------------------------------------------------------------------

def adj_bitmasks(A: np.ndarray) -> list[int]:
    n = len(A)
    masks = [0] * n
    for i in range(n):
        mask = 0
        row = A[i]
        for j in range(n):
            if row[j]:
                mask |= 1 << j
        masks[i] = mask
    return masks


def exact_alpha(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact maximum independent set via branch-and-bound on bitmasks."""
    n = len(A)
    if n == 0:
        return 0, []
    adj = adj_bitmasks(A)
    best_size = 0
    best_set = 0

    def rec(cand: int, chosen: int, sz: int) -> None:
        nonlocal best_size, best_set
        if sz + cand.bit_count() <= best_size:
            return
        if cand == 0:
            best_size = sz
            best_set = chosen
            return
        # Pick vertex in cand with maximum degree within cand (or min; pick first lowest bit).
        v_bit = cand & -cand
        v = v_bit.bit_length() - 1
        # Include v
        rec(cand & ~(adj[v] | v_bit), chosen | v_bit, sz + 1)
        # Exclude v
        rec(cand & ~v_bit, chosen, sz)

    rec((1 << n) - 1, 0, 0)
    witness = [i for i in range(n) if (best_set >> i) & 1]
    # Independent verification
    for i, u in enumerate(witness):
        for v in witness[i + 1 :]:
            assert A[u, v] == 0, f"Invalid independent set witness: edge ({u}, {v})"
    assert len(witness) == best_size
    return best_size, witness


def exact_omega(A: np.ndarray) -> tuple[int, list[int]]:
    return exact_alpha(complement(A))


def exact_odd_girth(A: np.ndarray) -> int | None:
    """Length of shortest odd cycle in A, or None if A is bipartite."""
    n = len(A)
    adj = [[j for j in range(n) if A[i, j]] for i in range(n)]
    best: int | None = None
    for s in range(n):
        dist = [-1] * n
        dist[s] = 0
        q: deque[int] = deque([s])
        while q:
            u = q.popleft()
            du = dist[u]
            if best is not None and 2 * du + 1 >= best:
                continue
            for v in adj[u]:
                if dist[v] == -1:
                    dist[v] = du + 1
                    q.append(v)
                elif dist[v] >= du:
                    cyc_len = du + dist[v] + 1
                    if cyc_len % 2 == 1:
                        if best is None or cyc_len < best:
                            best = cyc_len
    return best


def exact_chromatic_number(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact chromatic number chi(A) with a verified proper coloring witness."""
    n = len(A)
    if n == 0:
        return 0, []
    if int(A.sum()) == 0:
        return 1, [0] * n
    adj = adj_bitmasks(A)
    omega, _ = exact_omega(A)

    def try_k(k: int) -> list[int] | None:
        colors = [-1] * n
        # DSATUR-style backtracking
        def backtrack(num_colored: int) -> bool:
            if num_colored == n:
                return True
            best_v = -1
            best_sat = -1
            best_deg = -1
            best_avail = 0
            for v in range(n):
                if colors[v] != -1:
                    continue
                used = 0
                m = adj[v]
                while m:
                    b = m & -m
                    u = b.bit_length() - 1
                    cu = colors[u]
                    if cu != -1:
                        used |= 1 << cu
                    m &= ~b
                avail = ((1 << k) - 1) & ~used
                if avail == 0:
                    return False
                sat = used.bit_count()
                deg = adj[v].bit_count()
                if sat > best_sat or (sat == best_sat and deg > best_deg):
                    best_sat = sat
                    best_deg = deg
                    best_v = v
                    best_avail = avail
            max_used_color = max((c for c in colors if c != -1), default=-1)
            limit_c = min(k - 1, max_used_color + 1)
            for c in range(limit_c + 1):
                if (best_avail >> c) & 1:
                    colors[best_v] = c
                    if backtrack(num_colored + 1):
                        return True
                    colors[best_v] = -1
            return False

        if backtrack(0):
            return colors
        return None

    for k in range(max(1, omega), n + 1):
        col = try_k(k)
        if col is not None:
            for u in range(n):
                assert 0 <= col[u] < k
                for v in range(u + 1, n):
                    if A[u, v]:
                        assert col[u] != col[v]
            return k, col
    raise RuntimeError("Unreachable: chromatic number search failed")


# ---------------------------------------------------------------------------
# Exact co-homomorphism solver & independent witness checker
# ---------------------------------------------------------------------------

def verify_cohom_witness(A_G: np.ndarray, A_H: np.ndarray, phi: list[int]) -> bool:
    """Verify phi : Gbar -> Hbar is a graph homomorphism (G <= H)."""
    nG = len(A_G)
    nH = len(A_H)
    if len(phi) != nG:
        return False
    if any(not isinstance(x, int) or x < 0 or x >= nH for x in phi):
        return False
    for u in range(nG):
        fu = phi[u]
        for v in range(u + 1, nG):
            if A_G[u, v] == 0:
                fv = phi[v]
                if fu == fv or A_H[fu, fv] != 0:
                    return False
    return True


def find_cohom(
    A_G: np.ndarray,
    A_H: np.ndarray,
    inv_G: dict[str, Any] | None = None,
    inv_H: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Decide G <= H (homomorphism Gbar -> Hbar) with exact witness or proof reason."""
    nG, nH = len(A_G), len(A_H)
    if nG == 0:
        return {"holds": True, "witness": [], "reason": "empty_graph", "nodes": 0}
    Gbar = complement(A_G)
    Hbar = complement(A_H)
    g_adj = adj_bitmasks(Gbar)
    h_adj = adj_bitmasks(Hbar)
    g_edges = int(Gbar.sum() // 2)
    h_edges = int(Hbar.sum() // 2)

    if g_edges > 0 and h_edges == 0:
        return {
            "holds": False,
            "witness": None,
            "reason": "edgeless_target_complement",
            "nodes": 0,
        }

    # Sound necessary invariants (cannot produce false negatives).
    if inv_G is None:
        alpha_G, _ = exact_alpha(A_G)
        og_G = exact_odd_girth(Gbar)
        chi_G, _ = exact_chromatic_number(Gbar)
    else:
        alpha_G, og_G, chi_G = inv_G["alpha"], inv_G["odd_girth_bar"], inv_G["chi_bar"]
    if inv_H is None:
        alpha_H, _ = exact_alpha(A_H)
        og_H = exact_odd_girth(Hbar)
        chi_H, _ = exact_chromatic_number(Hbar)
    else:
        alpha_H, og_H, chi_H = inv_H["alpha"], inv_H["odd_girth_bar"], inv_H["chi_bar"]

    if alpha_G > alpha_H:
        return {
            "holds": False,
            "witness": None,
            "reason": f"alpha_obstruction ({alpha_G} > {alpha_H})",
            "nodes": 0,
        }
    if chi_G > chi_H:
        return {
            "holds": False,
            "witness": None,
            "reason": f"chi_complement_obstruction ({chi_G} > {chi_H})",
            "nodes": 0,
        }
    if og_G is not None and (og_H is None or og_G < og_H):
        return {
            "holds": False,
            "witness": None,
            "reason": f"odd_girth_complement_obstruction ({og_G} < {og_H})",
            "nodes": 0,
        }

    # Exact MRV + forward-checking backtracking for homomorphism Gbar -> Hbar.
    all_H = (1 << nH) - 1
    deg_G = [m.bit_count() for m in g_adj]
    domains = [all_H] * nG
    # Isolated vertices of Gbar can map anywhere; vertices with edges need Hbar degree >= 1.
    has_edge_H = sum((1 << v) for v in range(nH) if h_adj[v] != 0)
    for u in range(nG):
        if deg_G[u] > 0:
            domains[u] = has_edge_H
            if domains[u] == 0:
                return {
                    "holds": False,
                    "witness": None,
                    "reason": "no_edges_in_Hbar",
                    "nodes": 0,
                }

    assign = [-1] * nG
    nodes = 0
    g_nbrs = [[v for v in range(nG) if (g_adj[u] >> v) & 1] for u in range(nG)]

    def bt(doms: list[int], num_assigned: int) -> bool:
        nonlocal nodes
        nodes += 1
        if num_assigned == nG:
            return True
        # Pick unassigned vertex with smallest domain, tie-break by highest Gbar degree.
        best_u = -1
        best_sz = nH + 1
        best_d = -1
        for u in range(nG):
            if assign[u] != -1:
                continue
            sz = doms[u].bit_count()
            if sz == 0:
                return False
            if sz < best_sz or (sz == best_sz and deg_G[u] > best_d):
                best_sz = sz
                best_d = deg_G[u]
                best_u = u
        dmask = doms[best_u]
        while dmask:
            bit = dmask & -dmask
            c = bit.bit_length() - 1
            dmask &= ~bit
            assign[best_u] = c
            ndoms = doms.copy()
            ndoms[best_u] = bit
            ok = True
            allowed = h_adj[c]
            for v in g_nbrs[best_u]:
                if assign[v] == -1:
                    nv = ndoms[v] & allowed
                    if nv == 0:
                        ok = False
                        break
                    ndoms[v] = nv
                elif not ((allowed >> assign[v]) & 1):
                    ok = False
                    break
            if ok and bt(ndoms, num_assigned + 1):
                return True
            assign[best_u] = -1
        return False

    found = bt(domains, 0)
    if found:
        witness = [int(x) for x in assign]
        assert verify_cohom_witness(A_G, A_H, witness), "Internal error: bad witness"
        return {"holds": True, "witness": witness, "reason": "verified_map", "nodes": nodes}
    return {"holds": False, "witness": None, "reason": "exact_backtrack_exhausted", "nodes": nodes}


def build_preorder(
    graphs: dict[str, np.ndarray],
    names: tuple[str, ...],
    invariants: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Compute exact co-homomorphism preorder, equivalences, and Hasse cover edges."""
    leq: dict[str, dict[str, dict[str, Any]]] = {}
    true_pairs: list[dict[str, Any]] = []
    false_pairs: list[dict[str, Any]] = []
    for g in names:
        leq[g] = {}
        for h in names:
            if g == h:
                res = {"holds": True, "witness": list(range(len(graphs[g]))), "reason": "identity", "nodes": 0}
            else:
                res = find_cohom(graphs[g], graphs[h], invariants[g], invariants[h])
            leq[g][h] = res
            if g != h:
                entry = {"from": g, "to": h, "reason": res["reason"], "nodes": res["nodes"]}
                if res["holds"]:
                    entry["witness"] = res["witness"]
                    true_pairs.append(entry)
                else:
                    false_pairs.append(entry)

    # Check transitivity as a self-consistency invariant.
    for a in names:
        for b in names:
            if not leq[a][b]["holds"]:
                continue
            for c in names:
                if leq[b][c]["holds"]:
                    assert leq[a][c]["holds"], f"Transitivity bug: {a} <= {b} <= {c}"
                    # Also verify composed map!
                    f = leq[a][b]["witness"]
                    g = leq[b][c]["witness"]
                    comp = [g[x] for x in f]
                    assert verify_cohom_witness(graphs[a], graphs[c], comp)

    # Equivalence classes
    seen: set[str] = set()
    classes: list[list[str]] = []
    for g in names:
        if g in seen:
            continue
        cls = [h for h in names if leq[g][h]["holds"] and leq[h][g]["holds"]]
        classes.append(cls)
        seen.update(cls)

    # Hasse covering relations on equivalence-class representatives
    reps = [cls[0] for cls in classes]
    covers: list[dict[str, Any]] = []
    for a in reps:
        for b in reps:
            if a == b or not leq[a][b]["holds"]:
                continue
            if any(c != a and c != b and leq[a][c]["holds"] and leq[c][b]["holds"] for c in reps):
                continue
            covers.append({"from": a, "to": b, "witness": leq[a][b]["witness"]})

    # Forcing equations: any graph equivalent to Kbar_m (or K1) is pinned to exact value m (or 1).
    forced_values: dict[str, int] = {}
    for cls in classes:
        for anchor in ("K1", "Kbar_2", "Kbar_3", "Kbar_4"):
            if anchor in cls:
                val = 1 if anchor == "K1" else int(anchor.split("_")[1])
                for g in cls:
                    forced_values[g] = val

    return {
        "names": list(names),
        "matrix": {g: {h: leq[g][h]["holds"] for h in names} for g in names},
        "true_pairs": true_pairs,
        "false_pairs": false_pairs,
        "equivalence_classes": classes,
        "hasse_covers": covers,
        "forced_values": forced_values,
        "num_ordered_distinct_pairs": len(names) * (len(names) - 1),
        "num_true_distinct_pairs": len(true_pairs),
        "num_false_distinct_pairs": len(false_pairs),
    }


# ---------------------------------------------------------------------------
# Reference & adversarial Species 2 functionals (computed live from scratch)
# ---------------------------------------------------------------------------

def maximal_cliques(A: np.ndarray) -> list[tuple[int, ...]]:
    """Bron-Kerbosch with pivoting for maximal cliques."""
    n = len(A)
    adj = adj_bitmasks(A)
    cliques: list[int] = []

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            cliques.append(R)
            return
        u_pool = P | X
        u = max(
            (i for i in range(n) if (u_pool >> i) & 1),
            key=lambda i: (P & adj[i]).bit_count(),
        )
        cand = P & ~adj[u]
        while cand:
            v_bit = cand & -cand
            v = v_bit.bit_length() - 1
            bk(R | v_bit, P & adj[v], X & adj[v])
            P &= ~v_bit
            X |= v_bit
            cand &= ~v_bit

    bk(0, (1 << n) - 1, 0)
    return [tuple(i for i in range(n) if (c >> i) & 1) for c in cliques]


def compute_theta(A: np.ndarray) -> tuple[float, float]:
    """Lovasz vartheta(G) via CLARABEL SDP; returns (primal, dual)."""
    n = len(A)
    if n == 0:
        return 0.0, 0.0
    if n == 1:
        return 1.0, 1.0
    # Primal: max sum(X) s.t. X >= 0 (PSD), tr(X) = 1, X_ij = 0 on edges.
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, f"SDP primal failed: {prob.status}"
    primal = float(prob.value)

    # Dual: min t s.t. t*I - B >= 0, B_ij = 1 on non-edges and diagonal.
    t = cp.Variable()
    B = cp.Variable((n, n), symmetric=True)
    dcons = [t * np.eye(n) - B >> 0]
    for i in range(n):
        dcons.append(B[i, i] == 1.0)
        for j in range(i + 1, n):
            if A[i, j] == 0:
                dcons.append(B[i, j] == 1.0)
    dprob = cp.Problem(cp.Minimize(t), dcons)
    dprob.solve(solver=cp.CLARABEL)
    assert dprob.status == cp.OPTIMAL, f"SDP dual failed: {dprob.status}"
    dual = float(dprob.value)
    assert abs(primal - dual) < 1e-7, f"Theta primal/dual gap too large: {primal} vs {dual}"
    return primal, dual


def compute_chi_bar_f(A: np.ndarray) -> tuple[float, float]:
    """Fractional clique cover number chi_bar_f(G) via maximal-clique LP (HiGHS)."""
    n = len(A)
    cliques = maximal_cliques(A)
    m = len(cliques)
    C = np.zeros((n, m), dtype=float)
    for j, cl in enumerate(cliques):
        for v in cl:
            C[v, j] = 1.0
    res = linprog(np.ones(m), A_ub=-C, b_ub=-np.ones(n), bounds=(0.0, None), method="highs")
    assert res.success, f"chi_bar_f primal failed: {res.message}"
    dres = linprog(-np.ones(n), A_ub=C.T, b_ub=np.ones(m), bounds=(0.0, None), method="highs")
    assert dres.success, f"chi_bar_f dual failed: {dres.message}"
    assert abs(float(res.fun) - float(-dres.fun)) < 1e-10
    return float(res.fun), float(-dres.fun)


def compute_phi_rect(A: np.ndarray) -> tuple[float, int, int]:
    """Full-support fractional biclique cover of M = I + A (9805c248 Candidate B)."""
    n = len(A)
    M = ((A > 0) | np.eye(n, dtype=bool)).astype(int)
    rows = [sum(1 << v for v in range(n) if M[u, v]) for u in range(n)]
    unique_rows = set(rows)
    Bs = set(unique_rows)
    stack = list(unique_rows)
    while stack:
        b = stack.pop()
        for r in unique_rows:
            nb = b & r
            if nb and nb not in Bs:
                Bs.add(nb)
                stack.append(nb)
    rects_set: set[tuple[int, int]] = set()
    all_bits = (1 << n) - 1
    for B in Bs:
        Am = sum(1 << u for u in range(n) if (rows[u] & B) == B)
        B2 = all_bits
        for u in range(n):
            if (Am >> u) & 1:
                B2 &= rows[u]
        rects_set.add((Am, B2))
    rects = sorted(rects_set)
    ones = [(u, v) for u in range(n) for v in range(n) if M[u, v]]
    C = np.array(
        [[1.0 if ((Am >> u) & 1) and ((Bm >> v) & 1) else 0.0 for Am, Bm in rects] for u, v in ones],
        dtype=float,
    )
    res = linprog(np.ones(len(rects)), A_ub=-C, b_ub=-np.ones(len(ones)), bounds=(0.0, None), method="highs")
    assert res.success, f"phi_rect LP failed: {res.message}"
    return float(res.fun), len(rects), len(ones)


def induced_odd_holes(A: np.ndarray, min_len: int = 5) -> list[tuple[int, ...]]:
    """All induced odd cycles of length >= min_len (canonical vertex-set dedup)."""
    n = len(A)
    adj = [[j for j in range(n) if A[i, j]] for i in range(n)]
    found: set[tuple[int, ...]] = set()

    def dfs(start: int, curr: int, path: list[int], in_path_mask: int) -> None:
        length = len(path)
        for nxt in adj[curr]:
            if nxt <= start or ((in_path_mask >> nxt) & 1):
                continue
            # Chordless condition against interior vertices path[1 .. length-2].
            if any(A[nxt, path[p_idx]] for p_idx in range(1, length - 1)):
                continue
            if length >= 2 and A[nxt, start]:
                # Closes an induced cycle of length (length + 1).
                if (length + 1) >= min_len and (length + 1) % 2 == 1:
                    found.add(tuple(sorted(path + [nxt])))
                continue
            path.append(nxt)
            dfs(start, nxt, path, in_path_mask | (1 << nxt))
            path.pop()

    for s in range(n):
        dfs(s, s, [s], 1 << s)
    return sorted(found)


def compute_phi_oh(A: np.ndarray) -> tuple[float, int, int]:
    """Clique + induced odd-hole LP (9805c248 Candidate A)."""
    n = len(A)
    cliques = maximal_cliques(A)
    holes = induced_odd_holes(A, min_len=5)
    rows: list[np.ndarray] = []
    rhs: list[float] = []
    for cl in cliques:
        x = np.zeros(n, dtype=float)
        x[list(cl)] = 1.0
        rows.append(x)
        rhs.append(1.0)
    for h in holes:
        x = np.zeros(n, dtype=float)
        x[list(h)] = 1.0
        rows.append(x)
        rhs.append((len(h) - 1) / 2.0)
    res = linprog(-np.ones(n), A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(0.0, 1.0)] * n, method="highs")
    assert res.success, f"phi_oh LP failed: {res.message}"
    return float(-res.fun), len(cliques), len(holes)


def independence_polynomial(A: np.ndarray) -> list[int]:
    """Exact coefficients [i_0, i_1, ..., i_alpha] of I_G(x)."""
    n = len(A)
    adj = adj_bitmasks(A)
    counts = [0] * (n + 1)

    def rec(idx: int, banned: int, sz: int) -> None:
        if idx == n:
            counts[sz] += 1
            return
        # Skip idx
        rec(idx + 1, banned, sz)
        # Take idx if not banned
        if not ((banned >> idx) & 1):
            rec(idx + 1, banned | adj[idx], sz + 1)

    rec(0, 0, 0)
    while len(counts) > 1 and counts[-1] == 0:
        counts.pop()
    return counts


def eval_log_indep_poly(coeffs: list[int], lam: float) -> float:
    total = sum(c * (lam**k) for k, c in enumerate(coeffs))
    return math.log2(total)


# ---------------------------------------------------------------------------
# Audit protocol engine
# ---------------------------------------------------------------------------

def parse_number(x: Any) -> float:
    if isinstance(x, bool):
        raise ValueError(f"Boolean is not a valid functional value: {x!r}")
    if isinstance(x, (int, float)):
        v = float(x)
        if not math.isfinite(v):
            raise ValueError(f"Non-finite value: {x!r}")
        return v
    if isinstance(x, str):
        v = float(Fraction(x.strip()))
        if not math.isfinite(v):
            raise ValueError(f"Non-finite rational string: {x!r}")
        return v
    raise ValueError(f"Unsupported value type: {type(x).__name__} ({x!r})")


def audit_functional(
    raw_values: dict[str, Any],
    *,
    name: str,
    preorder: dict[str, Any],
    invariants: dict[str, dict[str, Any]],
    tol: float = 1e-12,
    strict_margin: float = STRICT_MARGIN,
) -> dict[str, Any]:
    """Audit any Species 2 functional values dict against co-homomorphism & monotonicity axioms."""
    vals: dict[str, float] = {}
    parse_errors: dict[str, str] = {}
    for g, raw in raw_values.items():
        if raw is None:
            continue
        try:
            vals[g] = parse_number(raw)
        except Exception as exc:  # noqa: BLE001
            parse_errors[g] = str(exc)

    validity_violations: list[dict[str, Any]] = []
    normalization_violations: list[dict[str, Any]] = []
    monotonicity_violations: list[dict[str, Any]] = []
    equivalence_violations: list[dict[str, Any]] = []

    # M0: Validity phi(G) >= alpha(G)
    for g in sorted(vals):
        if g in invariants:
            a = invariants[g]["alpha"]
            if vals[g] < a - tol:
                validity_violations.append(
                    {
                        "graph": g,
                        "value": vals[g],
                        "alpha": a,
                        "deficit": a - vals[g],
                    }
                )

    # M1: Normalization phi(K1)=1, phi(K2)=1, phi(Kbar_m)=m
    norm_targets = {"K1": 1.0, "K2": 1.0, "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0}
    for g, target in norm_targets.items():
        if g in vals and abs(vals[g] - target) > tol:
            normalization_violations.append(
                {
                    "graph": g,
                    "value": vals[g],
                    "expected": target,
                    "diff": vals[g] - target,
                    "kind": "below_anchor" if vals[g] < target - tol else "above_anchor",
                }
            )

    # M2: Co-homomorphism monotonicity for every certified G <= H present in vals
    checked_pairs = 0
    for edge in preorder["true_pairs"]:
        g, h = edge["from"], edge["to"]
        if g in vals and h in vals:
            checked_pairs += 1
            if vals[g] > vals[h] + tol:
                monotonicity_violations.append(
                    {
                        "from": g,
                        "to": h,
                        "phi_from": vals[g],
                        "phi_to": vals[h],
                        "excess": vals[g] - vals[h],
                        "witness": edge["witness"],
                    }
                )

    # M3: Co-homomorphism equivalence consistency
    for cls in preorder["equivalence_classes"]:
        present = [g for g in cls if g in vals]
        if len(present) < 2:
            continue
        vmin = min(vals[g] for g in present)
        vmax = max(vals[g] for g in present)
        if vmax - vmin > tol:
            equivalence_violations.append(
                {
                    "class": cls,
                    "present_values": {g: vals[g] for g in present},
                    "spread": vmax - vmin,
                }
            )

    # M4: Scalar gates (Gate 2, Gate 3, Complement Duality) when present
    scalar_gates: dict[str, Any] = {}
    if "C5" in vals:
        scalar_gates["gate2_C5_ge_sqrt5"] = vals["C5"] >= SQRT5 - tol
        scalar_gates["C5_minus_sqrt5"] = vals["C5"] - SQRT5
    if "C7" in vals:
        scalar_gates["gate3_C7_lt_vartheta"] = (
            vals["C7"] < VARTHETA_C7 - strict_margin * max(1.0, abs(VARTHETA_C7))
        )
        scalar_gates["gate3_C7_ge_Lean_LB"] = vals["C7"] >= THETA_LOWER_LEAN - 1e-14
        scalar_gates["vartheta_minus_C7"] = VARTHETA_C7 - vals["C7"]
    if "Cbar7" in vals:
        scalar_gates["gate3_Cbar7_gt_vartheta_comp"] = (
            vals["Cbar7"] > VARTHETA_C7_COMP + strict_margin * max(1.0, abs(VARTHETA_C7_COMP))
        )
        scalar_gates["Cbar7_minus_vartheta_comp"] = vals["Cbar7"] - VARTHETA_C7_COMP
    if "C7" in vals and "Cbar7" in vals:
        prod = vals["C7"] * vals["Cbar7"]
        scalar_gates["complement_duality_ge_7"] = prod >= 7.0 - 1e-9
        scalar_gates["C7_x_Cbar7_product"] = prod

    # M5: Product submultiplicativity if present
    submult_checks: dict[str, Any] = {}
    for prod_key, a_key, b_key in (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    ):
        if prod_key in vals and a_key in vals and b_key in vals:
            rhs = vals[a_key] * vals[b_key]
            submult_checks[prod_key] = {
                "lhs": vals[prod_key],
                "rhs": rhs,
                "excess": vals[prod_key] - rhs,
                "passed": vals[prod_key] <= rhs + tol,
            }

    # Which core/extended graphs were missing?
    missing_core = [g for g in CORE_GRAPHS if g not in vals]
    missing_extended = [g for g in EXTENDED_GRAPHS if g not in vals]

    # Core-7-only monotonicity check count
    core_set = set(CORE_GRAPHS)
    core_mono_violations = [
        v for v in monotonicity_violations if v["from"] in core_set and v["to"] in core_set
    ]
    core_checked = sum(
        1
        for edge in preorder["true_pairs"]
        if edge["from"] in core_set
        and edge["to"] in core_set
        and edge["from"] in vals
        and edge["to"] in vals
    )

    spectral_monotone_pass = (
        len(parse_errors) == 0
        and len(validity_violations) == 0
        and len(normalization_violations) == 0
        and len(monotonicity_violations) == 0
        and len(equivalence_violations) == 0
    )
    all_scalar_pass = bool(
        scalar_gates.get("gate2_C5_ge_sqrt5", False)
        and scalar_gates.get("gate3_C7_lt_vartheta", False)
        and scalar_gates.get("gate3_Cbar7_gt_vartheta_comp", False)
        and scalar_gates.get("complement_duality_ge_7", False)
        and scalar_gates.get("gate3_C7_ge_Lean_LB", False)
    )
    strict_monotonicity_only_pass = len(monotonicity_violations) == 0 and len(validity_violations) == 0

    return {
        "name": name,
        "values": vals,
        "parse_errors": parse_errors,
        "tolerance": tol,
        "missing_core_graphs": missing_core,
        "missing_extended_graphs": missing_extended,
        "checked_pairs_total": checked_pairs,
        "checked_pairs_core7": core_checked,
        "validity_violations": validity_violations,
        "normalization_violations": normalization_violations,
        "monotonicity_violations": monotonicity_violations,
        "core7_monotonicity_violations": core_mono_violations,
        "equivalence_violations": equivalence_violations,
        "scalar_gates": scalar_gates,
        "submult_checks": submult_checks,
        "summary": {
            "passed_monotonicity_and_validity": strict_monotonicity_only_pass,
            "passed_all_cohom_spectral_checks": spectral_monotone_pass,
            "passed_strict_C7_scalar_gates": all_scalar_pass,
            "num_validity_violations": len(validity_violations),
            "num_normalization_violations": len(normalization_violations),
            "num_monotonicity_violations": len(monotonicity_violations),
            "num_core7_monotonicity_violations": len(core_mono_violations),
            "num_equivalence_violations": len(equivalence_violations),
        },
    }


def _load_external_values_from_manifest(manifest_path: Path, timeout: float = 60.0) -> tuple[str, dict[str, Any]]:
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    cid = str(manifest.get("candidate_id", manifest_path.parent.name))
    script_rel = Path(manifest["script"])
    script = (manifest_path.parent / script_rel).resolve()
    if script_rel.is_absolute() or not script.is_relative_to(manifest_path.parent.resolve()):
        raise ValueError(f"Manifest script escapes directory: {script_rel}")
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(script)],
        cwd=str(script.parent),
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=True,
    )
    out = json.loads(proc.stdout)
    values = out["values"] if isinstance(out, dict) and isinstance(out.get("values"), dict) else out
    return cid, values


def run_benchmark_suite(graphs: dict[str, np.ndarray], invariants: dict[str, dict[str, Any]], preorder_ext: dict[str, Any], preorder_core: dict[str, Any]) -> dict[str, Any]:
    """Run positive and adversarial regression benchmarks computed live from first principles."""
    # 1. Exact Lovasz vartheta(G) and vartheta(Gbar) via CLARABEL SDP
    theta_vals: dict[str, float] = {}
    theta_dual_vals: dict[str, float] = {}
    theta_comp_vals: dict[str, float] = {}
    for g in EXTENDED_GRAPHS:
        p, d = compute_theta(graphs[g])
        theta_vals[g] = p
        theta_dual_vals[g] = d
        pc, _ = compute_theta(complement(graphs[g]))
        theta_comp_vals[g] = pc

    # Verify exact known closed-form anchors for theta (for self-calibration)
    cos_pi_7 = math.cos(math.pi / 7.0)
    cos_pi_9 = math.cos(math.pi / 9.0)
    theta_exact_checks = {
        "K1": 1.0,
        "K2": 1.0,
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P4": 2.0,
        "P6": 3.0,
        "C5": math.sqrt(5.0),
        "C7": 7.0 * cos_pi_7 / (1.0 + cos_pi_7),
        "Cbar7": 1.0 + 1.0 / cos_pi_7,
        "C9": 9.0 * cos_pi_9 / (1.0 + cos_pi_9),
        "Pet": 4.0,
    }
    max_theta_err = max(abs(theta_vals[g] - theta_exact_checks[g]) for g in EXTENDED_GRAPHS)
    assert max_theta_err < 5e-8, f"Lovasz theta calibration error: {max_theta_err}"

    # 2. Fractional clique cover chi_bar_f(G) via HiGHS LP
    chibarf_vals: dict[str, float] = {}
    for g in EXTENDED_GRAPHS:
        p, _ = compute_chi_bar_f(graphs[g])
        chibarf_vals[g] = p

    # 3. Independence number alpha(G) (exact branch-and-bound)
    alpha_vals = {g: float(invariants[g]["alpha"]) for g in EXTENDED_GRAPHS}

    # 4. phi_rect(G): 9805c248 Candidate B (full-support fractional biclique cover of I + A)
    phi_rect_vals: dict[str, float] = {}
    phi_rect_meta: dict[str, dict[str, int]] = {}
    for g in EXTENDED_GRAPHS:
        val, nr, no = compute_phi_rect(graphs[g])
        phi_rect_vals[g] = val
        phi_rect_meta[g] = {"num_maximal_rects": nr, "num_ones": no}

    # 5. phi_OH(G): 9805c248 Candidate A (clique + induced odd-hole LP)
    phi_oh_vals: dict[str, float] = {}
    phi_oh_meta: dict[str, dict[str, int]] = {}
    for g in EXTENDED_GRAPHS:
        val, nc, nh = compute_phi_oh(graphs[g])
        phi_oh_vals[g] = val
        phi_oh_meta[g] = {"num_maximal_cliques": nc, "num_induced_odd_holes": nh}

    # 6. F_t complement-reflection theta mixture (9805c248 Candidate I) at t=0.01 and t=0.03
    ft_001 = {g: (theta_vals[g] ** 0.99) * (theta_comp_vals[g] ** 0.01) for g in EXTENDED_GRAPHS}
    ft_003 = {g: (theta_vals[g] ** 0.97) * (theta_comp_vals[g] ** 0.03) for g in EXTENDED_GRAPHS}

    # 7. Positive hard-core log-partition log2 I_G(lambda=1) (E5_T3 analogue)
    indep_polys = {g: independence_polynomial(graphs[g]) for g in EXTENDED_GRAPHS}
    log_hc_1 = {g: eval_log_indep_poly(indep_polys[g], 1.0) for g in EXTENDED_GRAPHS}

    # 8. Synthetic Gate-v6-evading adversary (passes all v6 scalar gates + Cbar7<=C5<=C7 + submult,
    #    violates P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7)
    spoof_v6 = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.15,
        "C4": 2.05,
        "P6": 3.30,
        "C5": 2.24,
        "C7": 3.29,
        "Cbar7": 2.13,
        "C9": 4.10,
        "Pet": 4.00,
        "C5_sq": 5.00,
        "C7_sq": 10.00,
        "C7_x_Cbar7": 7.00,
    }

    # 9. Synthetic Core-7-only adversary (passes ALL v7 anchor equalities Kbar_2=P3=C4=2,
    #    Kbar_3=P6=3, Kbar_4=4, Cbar7<=C5<=C7, Gate 2 & Gate 3, submult — and ONLY fails a
    #    C9/Pet co-homomorphism edge inside the core-7 poset!)
    spoof_core7 = {
        "K1": 1.0,
        "K2": 1.0,
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P4": 2.0,
        "P6": 3.0,
        "C5": 2.24,
        "C7": 3.29,
        "Cbar7": 2.13,
        "C9": 4.05,
        "Pet": 4.00,
        "C5_sq": 5.00,
        "C7_sq": 10.00,
        "C7_x_Cbar7": 7.00,
    }
    # Check whether C9 <= Pet or Pet <= C9 or C9 <= C7 holds and induce a clean violation
    if preorder_core["matrix"]["C9"]["C7"]:
        spoof_core7["C9"] = 3.35  # valid (>= alpha(C9)=4? Wait alpha(C9)=4!)
    # Wait: alpha(C9)=4 > 3.29, so C9 <= C7 is IMPOSSIBLE! Let's check exact edge between
    # C9, Pet, C7, C5, Cbar7 and set a valid (>= alpha) violation automatically:
    core_spoof_target: tuple[str, str] | None = None
    for edge in preorder_core["true_pairs"]:
        g, h = edge["from"], edge["to"]
        if g in ("C9", "Pet") or h in ("C9", "Pet"):
            if g in ("K2", "P6"):
                continue
            if h in ("K2", "P6"):
                continue
            core_spoof_target = (g, h)
            break
    if core_spoof_target is not None:
        g, h = core_spoof_target
        spoof_core7[g] = spoof_core7[h] + 0.15

    benchmarks: list[tuple[str, dict[str, Any], float, str]] = [
        ("lovasz_vartheta_sdp", theta_vals, 5e-8, "positive_control"),
        ("fractional_clique_cover_chi_bar_f", chibarf_vals, 1e-9, "positive_control_above_theta"),
        ("independence_number_alpha", alpha_vals, 1e-12, "monotone_but_fails_gate2"),
        ("phi_rect_9805c248_B", phi_rect_vals, 1e-9, "adversarial_kill"),
        ("phi_OH_9805c248_A", phi_oh_vals, 1e-9, "adversarial_kill"),
        ("F_t_reflection_t0.01_9805c248_I", ft_001, 5e-8, "adversarial_kill"),
        ("F_t_reflection_t0.03_9805c248_I", ft_003, 5e-8, "adversarial_kill"),
        ("log2_hardcore_I_G_lam1_E5_T3", log_hc_1, 1e-9, "adversarial_kill"),
        ("synthetic_v6_gate_spoof", spoof_v6, 1e-12, "adversarial_kill"),
    ]
    if core_spoof_target is not None:
        benchmarks.append(("synthetic_core7_spoof", spoof_core7, 1e-12, "adversarial_kill"))

    results: dict[str, Any] = {}
    for bname, bvals, btol, role in benchmarks:
        rep = audit_functional(bvals, name=bname, preorder=preorder_ext, invariants=invariants, tol=btol)
        rep["benchmark_role"] = role
        results[bname] = rep

    # Strict regression assertions confirming every control behaves as mathematically required
    assert results["lovasz_vartheta_sdp"]["summary"]["passed_all_cohom_spectral_checks"], (
        "FAIL: Lovasz vartheta must pass all co-homomorphism & validity checks!"
    )
    assert not results["lovasz_vartheta_sdp"]["summary"]["passed_strict_C7_scalar_gates"]

    assert results["fractional_clique_cover_chi_bar_f"]["summary"]["passed_all_cohom_spectral_checks"], (
        "FAIL: chi_bar_f must pass all co-homomorphism & validity checks!"
    )
    assert not results["fractional_clique_cover_chi_bar_f"]["summary"]["passed_strict_C7_scalar_gates"]

    assert results["independence_number_alpha"]["summary"]["passed_all_cohom_spectral_checks"]
    assert not results["independence_number_alpha"]["scalar_gates"]["gate2_C5_ge_sqrt5"]

    # Every adversarial kill MUST fail at least one co-homomorphism / normalization / validity axiom!
    for kill_name in (
        "phi_rect_9805c248_B",
        "phi_OH_9805c248_A",
        "F_t_reflection_t0.01_9805c248_I",
        "F_t_reflection_t0.03_9805c248_I",
        "log2_hardcore_I_G_lam1_E5_T3",
        "synthetic_v6_gate_spoof",
    ):
        assert not results[kill_name]["summary"]["passed_all_cohom_spectral_checks"], (
            f"FAIL: adversarial control {kill_name} slipped past the audit!"
        )
    if core_spoof_target is not None:
        assert not results["synthetic_core7_spoof"]["summary"]["passed_all_cohom_spectral_checks"]

    # Exact verification of known historical kills
    assert any(
        v["from"] == "P4" and v["to"] == "Kbar_2"
        for v in results["phi_rect_9805c248_B"]["monotonicity_violations"]
    ), "phi_rect must be caught failing P4 <= Kbar_2"
    assert any(
        v["from"] == "Cbar7" and v["to"] == "C5"
        for v in results["phi_OH_9805c248_A"]["monotonicity_violations"]
    ), "phi_OH must be caught failing Cbar7 <= C5"
    assert any(
        v["graph"] == "P6" for v in results["F_t_reflection_t0.01_9805c248_I"]["validity_violations"]
    ), "F_t must be caught failing validity on P6"
    assert any(
        v["graph"] == "Kbar_2"
        for v in results["F_t_reflection_t0.01_9805c248_I"]["normalization_violations"]
    ), "F_t must be caught failing normalization on Kbar_2"
    assert any(
        v["from"] == "Cbar7" and v["to"] == "C5"
        for v in results["log2_hardcore_I_G_lam1_E5_T3"]["monotonicity_violations"]
    ), "log2 I_G(1) must be caught failing Cbar7 <= C5"

    return {
        "max_theta_calibration_err": max_theta_err,
        "theta_exact_closed_form": theta_exact_checks,
        "theta_dual_values": theta_dual_vals,
        "phi_rect_meta": phi_rect_meta,
        "phi_oh_meta": phi_oh_meta,
        "indep_polys": indep_polys,
        "core_spoof_edge": list(core_spoof_target) if core_spoof_target else None,
        "benchmarks": results,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit-json", type=Path, help="Audit an external Species 2 values JSON file")
    parser.add_argument("--audit-manifest", type=Path, help="Audit a tournament candidate manifest.json")
    parser.add_argument("--tol", type=float, default=1e-12, help="Tolerance for external audits (default 1e-12)")
    parser.add_argument("--json-out", type=Path, help="Optional JSON output path")
    args = parser.parse_args(argv)

    t0 = time.monotonic()
    graphs = build_graphs()
    invariants: dict[str, dict[str, Any]] = {}
    for name in EXTENDED_GRAPHS:
        A = graphs[name]
        Abar = complement(A)
        alpha_v, alpha_w = exact_alpha(A)
        omega_v, omega_w = exact_omega(A)
        og_bar = exact_odd_girth(Abar)
        chi_bar, chi_bar_w = exact_chromatic_number(Abar)
        invariants[name] = {
            **graph_stats(A),
            "alpha": alpha_v,
            "alpha_witness": alpha_w,
            "omega": omega_v,
            "omega_witness": omega_w,
            "odd_girth_bar": og_bar,
            "chi_bar": chi_bar,
            "chi_bar_coloring": chi_bar_w,
        }

    preorder_core = build_preorder(graphs, CORE_GRAPHS, invariants)
    preorder_ext = build_preorder(graphs, EXTENDED_GRAPHS, invariants)

    # Also record exact relations on the supplemental complement graphs Cbar5, Cbar9, Petbar
    # (just verifying symmetry / non-trivial edges like Cbar9 <= Cbar7? etc.)
    for sname in SUPPLEMENTAL_GRAPHS:
        A = graphs[sname]
        Abar = complement(A)
        alpha_v, alpha_w = exact_alpha(A)
        omega_v, omega_w = exact_omega(A)
        invariants[sname] = {
            **graph_stats(A),
            "alpha": alpha_v,
            "alpha_witness": alpha_w,
            "omega": omega_v,
            "omega_witness": omega_w,
            "odd_girth_bar": exact_odd_girth(Abar),
            "chi_bar": exact_chromatic_number(Abar)[0],
        }
    supplemental_edges: list[dict[str, Any]] = []
    for g in ("C9", "Pet", "C7", "Cbar7", "C5", "Cbar9", "Petbar"):
        for h in ("C9", "Pet", "C7", "Cbar7", "C5", "Cbar9", "Petbar"):
            if g == h or (g in EXTENDED_GRAPHS and h in EXTENDED_GRAPHS):
                continue
            res = find_cohom(graphs[g], graphs[h], invariants[g], invariants[h])
            if res["holds"]:
                supplemental_edges.append({"from": g, "to": h, "witness": res["witness"]})

    # External audit mode
    if args.audit_json or args.audit_manifest:
        if args.audit_json and args.audit_manifest:
            parser.error("Provide at most one of --audit-json or --audit-manifest")
        if args.audit_json:
            raw = json.loads(args.audit_json.read_text(encoding="utf-8"))
            values = raw["values"] if isinstance(raw, dict) and isinstance(raw.get("values"), dict) else raw
            cname = str(raw.get("candidate_id", args.audit_json.stem)) if isinstance(raw, dict) else args.audit_json.stem
        else:
            cname, values = _load_external_values_from_manifest(args.audit_manifest.resolve())
        report = audit_functional(values, name=cname, preorder=preorder_ext, invariants=invariants, tol=args.tol)
        report["runtime_seconds"] = round(time.monotonic() - t0, 6)
        text = json.dumps(report, indent=2, sort_keys=True) + "\n"
        if args.json_out:
            args.json_out.write_text(text, encoding="utf-8")
        print(text, end="")
        return 0 if report["summary"]["passed_all_cohom_spectral_checks"] else 2

    # Default mode: build exact preorder + run full adversarial self-test suite
    suite = run_benchmark_suite(graphs, invariants, preorder_ext, preorder_core)
    elapsed = round(time.monotonic() - t0, 6)

    output = {
        "protocol": "p6_w17_species2_cohom_monotonicity_audit_v1",
        "definition": "G <= H iff exists graph homomorphism phi : Gbar -> Hbar (distinct non-edges of G map to distinct non-edges of H).",
        "runtime_seconds": elapsed,
        "core_graphs": list(CORE_GRAPHS),
        "extended_graphs": list(EXTENDED_GRAPHS),
        "invariants": {k: invariants[k] for k in EXTENDED_GRAPHS},
        "preorder_core7": preorder_core,
        "preorder_extended14": preorder_ext,
        "supplemental_complement_edges": supplemental_edges,
        "suite": suite,
    }

    out_path = args.json_out or (Path(__file__).resolve().parent / "output.json")
    out_path.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    # Compact human-readable stdout report
    print(f"=== p6_w17 Co-Homomorphism Monotonicity Audit (runtime={elapsed:.3f}s) ===")
    print(
        f"Core-7 preorder: {preorder_core['num_true_distinct_pairs']}/"
        f"{preorder_core['num_ordered_distinct_pairs']} distinct ordered pairs hold"
    )
    print(f"Core-7 equiv classes: {preorder_core['equivalence_classes']}")
    print("Core-7 Hasse covers:", [(e["from"], e["to"]) for e in preorder_core["hasse_covers"]])
    print(
        f"Extended-14 preorder: {preorder_ext['num_true_distinct_pairs']}/"
        f"{preorder_ext['num_ordered_distinct_pairs']} distinct ordered pairs hold"
    )
    print(f"Extended-14 equiv classes: {preorder_ext['equivalence_classes']}")
    print("Extended-14 Hasse covers:", [(e["from"], e["to"]) for e in preorder_ext["hasse_covers"]])
    print(f"Forced values from K1/Kbar_m equivalences: {preorder_ext['forced_values']}")
    print(f"Max Lovasz theta calibration error: {suite['max_theta_calibration_err']:.2e}")
    print("\n--- Benchmark Suite ---")
    print(
        f"{'Functional':34s} {'Pass?':6s} {'Val':4s} {'Nrm':4s} {'Mono':5s} {'C7-m':5s} {'Eqv':4s} {'G2/G3?'}"
    )
    for bname, rep in suite["benchmarks"].items():
        s = rep["summary"]
        print(
            f"{bname:34s} "
            f"{'PASS' if s['passed_all_cohom_spectral_checks'] else 'FAIL':6s} "
            f"{s['num_validity_violations']:4d} "
            f"{s['num_normalization_violations']:4d} "
            f"{s['num_monotonicity_violations']:5d} "
            f"{s['num_core7_monotonicity_violations']:5d} "
            f"{s['num_equivalence_violations']:4d} "
            f"{'YES' if s['passed_strict_C7_scalar_gates'] else 'no'}"
        )
    print(f"\nWrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
