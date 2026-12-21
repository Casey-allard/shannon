#!/opt/homebrew/opt/python@3.15/bin/python3
"""Core graph library, exact co-homomorphism finder, and convex-corner closure
operator engine for r2_p2_w07.

Runs strictly under Python 3.15 with zero warnings and zero external state.
"""
from __future__ import annotations

import itertools
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog


VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
R_THETA_C7 = 1.0 / VARTHETA_C7
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
R_THETA_CBAR7 = 1.0 / VARTHETA_CBAR7
THETA_LOWER_LEAN = 3.258840066218353
R_UPPER_LEAN = 1.0 / THETA_LOWER_LEAN
SQRT5 = math.sqrt(5.0)
R_SQRT5 = 1.0 / SQRT5


@dataclass(frozen=True)
class Graph:
    name: str
    n: int
    adj: np.ndarray  # bool (n, n), symmetric, zero diagonal
    vertex_transitive: bool = True

    def complement(self, name: str | None = None) -> "Graph":
        comp = ~self.adj.copy()
        np.fill_diagonal(comp, False)
        return Graph(name or f"comp_{self.name}", self.n, comp, self.vertex_transitive)

    def strong_product(self, other: "Graph", name: str | None = None) -> "Graph":
        # Two distinct pairs (u1, v1) != (u2, v2) are adjacent in G ⊠ H iff
        # (u1 == u2 or adj_G[u1, u2]) and (v1 == v2 or adj_H[v1, v2]).
        cg = self.adj | np.eye(self.n, dtype=bool)
        ch = other.adj | np.eye(other.n, dtype=bool)
        prod = np.kron(cg, ch)
        np.fill_diagonal(prod, False)
        return Graph(
            name or f"{self.name}_x_{other.name}",
            self.n * other.n,
            prod,
            self.vertex_transitive and other.vertex_transitive,
        )

    def disjoint_union(self, other: "Graph", name: str | None = None) -> "Graph":
        n = self.n + other.n
        adj = np.zeros((n, n), dtype=bool)
        adj[: self.n, : self.n] = self.adj
        adj[self.n :, self.n :] = other.adj
        return Graph(name or f"{self.name}_sq_{other.name}", n, adj, False)


def make_cycle(k: int, name: str | None = None) -> Graph:
    adj = np.zeros((k, k), dtype=bool)
    for i in range(k):
        adj[i, (i + 1) % k] = True
        adj[(i + 1) % k, i] = True
    return Graph(name or f"C{k}", k, adj, True)


def make_path(k: int, name: str | None = None) -> Graph:
    adj = np.zeros((k, k), dtype=bool)
    for i in range(k - 1):
        adj[i, i + 1] = True
        adj[i + 1, i] = True
    return Graph(name or f"P{k}", k, adj, False)


def make_complete(k: int, name: str | None = None) -> Graph:
    adj = np.ones((k, k), dtype=bool)
    np.fill_diagonal(adj, False)
    return Graph(name or f"K_{k}", k, adj, True)


def make_empty(k: int, name: str | None = None) -> Graph:
    return Graph(name or f"Kbar_{k}", k, np.zeros((k, k), dtype=bool), True)


def make_petersen() -> Graph:
    verts = list(itertools.combinations(range(5), 2))
    n = len(verts)
    adj = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(i + 1, n):
            if set(verts[i]).isdisjoint(verts[j]):
                adj[i, j] = adj[j, i] = True
    return Graph("Pet", n, adj, True)


def make_paley(q: int) -> Graph:
    # Quadratic residues mod prime q == 1 mod 4
    qr = {(x * x) % q for x in range(1, q)}
    adj = np.zeros((q, q), dtype=bool)
    for i in range(q):
        for j in range(i + 1, q):
            if (j - i) % q in qr:
                adj[i, j] = adj[j, i] = True
    return Graph(f"Paley{q}", q, adj, True)


def build_graphs() -> dict[str, Graph]:
    c5 = make_cycle(5, "C5")
    c7 = make_cycle(7, "C7")
    cbar7 = c7.complement("Cbar7")
    c9 = make_cycle(9, "C9")
    cbar9 = c9.complement("Cbar9")
    c13 = make_cycle(13, "C13")
    pet = make_petersen()
    petbar = pet.complement("Petbar")
    k1 = make_empty(1, "K_1")
    return {
        "K_2": make_complete(2, "K_2"),
        "Kbar_2": make_empty(2, "Kbar_2"),
        "Kbar_3": make_empty(3, "Kbar_3"),
        "Kbar_4": make_empty(4, "Kbar_4"),
        "P3": make_path(3, "P3"),
        "C4": make_cycle(4, "C4"),
        "P6": make_path(6, "P6"),
        "C9": c9,
        "Cbar9": cbar9,
        "C13": c13,
        "Pet": pet,
        "Petbar": petbar,
        "C5": c5,
        "C7": c7,
        "Cbar7": cbar7,
        "C5_sq": c5.strong_product(c5, "C5_sq"),
        "C7_sq": c7.strong_product(c7, "C7_sq"),
        "C9_sq": c9.strong_product(c9, "C9_sq"),
        "C7_x_Cbar7": c7.strong_product(cbar7, "C7_x_Cbar7"),
        "Cbar7_sq_K1": cbar7.disjoint_union(k1, "Cbar7_sq_K1"),
    }


def maximal_independent_sets(g: Graph) -> list[tuple[int, ...]]:
    """Bron-Kerbosch with pivoting on complement of g (i.e. independent sets of g)."""
    n = g.n
    non_adj = [0] * n
    for i in range(n):
        mask = 0
        for j in range(n):
            if i != j and not g.adj[i, j]:
                mask |= 1 << j
        non_adj[i] = mask

    results: list[tuple[int, ...]] = []

    def bk(r: int, p: int, x: int) -> None:
        if p == 0 and x == 0:
            results.append(tuple(i for i in range(n) if (r >> i) & 1))
            return
        u_mask = p | x
        # pick pivot with max degree in p
        pivot = -1
        best_deg = -1
        tmp = u_mask
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            deg = (p & non_adj[v]).bit_count()
            if deg > best_deg:
                best_deg = deg
                pivot = v
            tmp ^= lsb
        cand = p & ~non_adj[pivot]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            bk(r | lsb, p & non_adj[v], x & non_adj[v])
            p ^= lsb
            x |= lsb
            cand ^= lsb

    bk(0, (1 << n) - 1, 0)
    return sorted(results)


def maximal_cliques(g: Graph) -> list[tuple[int, ...]]:
    return maximal_independent_sets(g.complement())


def lovasz_theta_weighted(g: Graph, weights: np.ndarray) -> tuple[float, np.ndarray, dict]:
    """Compute weighted Lovasz theta(G, w) = max_{b in TH(Gbar)} w . b via CLARABEL.

    By Grötschel-Lovász-Schrijver:
        TH(Gbar) = {b >= 0 : exists X psd, X_00 = 1, X_0i = X_ii = b_i,
                             X_ij = 0 for all i != j with {i,j} NOT in E(G)}.
    Wait: check on Kbar_2 (no edges, non-edge {0,1}): X_12 = 0 => b0 + b1 <= 1!
    Check on K_2 (edge {0,1}, no non-edges): X_12 free => b0 = b1 = 1!
    Check on C5 (uniform): r = 1/sqrt(5), so sum(b) = sqrt(5) = theta(C5)!
    Check on C7 (uniform): r = 1/vartheta(C7) = 0.3014166092, sum(b) = 7/vartheta(C7) = vartheta(Cbar7)!
    WAIT: check the sign! For an independent set I of G, all pairs in I are non-edges,
    so X_I = diag(b_I) and X_0I = b_I, Schur complement diag(b_I) - b_I b_I^T >= 0 => sum_{i in I} b_i <= 1!
    So indeed TH(Gbar) subseteq STAB(G)^o, and max_{b in TH(Gbar)} 1.b = theta(Gbar)!
    Therefore for uniform w = 1 on vertex-transitive G, the optimizer is b = (1/theta(G)) * 1,
    and max_{b in TH(Gbar)} 1.b = n / theta(G) = theta(Gbar)!
    """
    n = g.n
    w = np.asarray(weights, dtype=float)
    X = cp.Variable((n + 1, n + 1), symmetric=True)
    constraints = [X >> 0, X[0, 0] == 1.0]
    for i in range(n):
        constraints.append(X[0, i + 1] == X[i + 1, i + 1])
    for i in range(n):
        for j in range(i + 1, n):
            if not g.adj[i, j]:
                constraints.append(X[i + 1, j + 1] == 0.0)
    b = cp.hstack([X[i + 1, i + 1] for i in range(n)])
    prob = cp.Problem(cp.Maximize(w @ b), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status == cp.OPTIMAL, f"CLARABEL failed on {g.name}: {prob.status}"
    bv = np.maximum(0.0, np.asarray(b.value, dtype=float))
    Xv = np.asarray(X.value, dtype=float)
    # Dual matrix check
    dual_eigs = [float(np.min(np.linalg.eigvalsh(constraints[0].dual_value)))]
    receipt = {
        "solver": "CLARABEL",
        "status": str(prob.status),
        "min_primal_eig": float(np.min(np.linalg.eigvalsh(Xv))),
        "min_dual_eig": min(dual_eigs),
        "value": float(prob.value),
    }
    return float(prob.value), bv, receipt


def find_cohom_maps(g: Graph, h: Graph, limit: int = 1) -> list[tuple[int, ...]]:
    """Find co-homomorphisms f: G <= H, i.e., homomorphisms Gbar -> Hbar.

    So for every u != v with NOT g.adj[u, v], we require f(u) != f(v) and NOT h.adj[f(u), f(v)].
    """
    ng, nh = g.n, h.n
    gbar_adj = [
        [v for v in range(ng) if v != u and not g.adj[u, v]]
        for u in range(ng)
    ]
    hbar_adj = [
        {v for v in range(nh) if v != u and not h.adj[u, v]}
        for u in range(nh)
    ]
    # Order vertices of g by descending degree in gbar
    order = sorted(range(ng), key=lambda u: -len(gbar_adj[u]))
    assign = [-1] * ng
    found: list[tuple[int, ...]] = []

    def backtrack(idx: int) -> None:
        if len(found) >= limit:
            return
        if idx == ng:
            found.append(tuple(assign))
            return
        u = order[idx]
        cands = None
        for nb in gbar_adj[u]:
            if assign[nb] != -1:
                if cands is None:
                    cands = set(hbar_adj[assign[nb]])
                else:
                    cands &= hbar_adj[assign[nb]]
                if not cands:
                    return
        if cands is None:
            cand_list = list(range(nh))
        else:
            cand_list = sorted(cands)
        for w in cand_list:
            assign[u] = w
            backtrack(idx + 1)
            assign[u] = -1
            if len(found) >= limit:
                return

    backtrack(0)
    return found


def find_nonuniform_cohom_maps(g: Graph, h: Graph, max_distinct_mults: int = 200) -> list[tuple[tuple[int, ...], tuple[int, ...]]]:
    """Find all distinct multiplicity vectors mu_f of co-homomorphisms f: G <= H
    (fixing f(0)=0 if h is vertex-transitive, up to a small cap)."""
    ng, nh = g.n, h.n
    gbar_adj = [[v for v in range(ng) if v != u and not g.adj[u, v]] for u in range(ng)]
    hbar_adj = [{v for v in range(nh) if v != u and not h.adj[u, v]} for u in range(nh)]
    order = sorted(range(ng), key=lambda u: -len(gbar_adj[u]))
    assign = [-1] * ng
    seen_mult: set[tuple[int, ...]] = set()
    out: list[tuple[tuple[int, ...], tuple[int, ...]]] = []

    def backtrack(idx: int) -> None:
        if len(out) >= max_distinct_mults:
            return
        if idx == ng:
            mult = [0] * nh
            for w in assign:
                mult[w] += 1
            mt = tuple(mult)
            if mt not in seen_mult:
                seen_mult.add(mt)
                out.append((tuple(assign), mt))
            return
        u = order[idx]
        if idx == 0 and h.vertex_transitive:
            cand_list = [0]
        else:
            cands = None
            for nb in gbar_adj[u]:
                if assign[nb] != -1:
                    if cands is None:
                        cands = set(hbar_adj[assign[nb]])
                    else:
                        cands &= hbar_adj[assign[nb]]
                    if not cands:
                        return
            cand_list = list(range(nh)) if cands is None else sorted(cands)
        for w in cand_list:
            assign[u] = w
            backtrack(idx + 1)
            assign[u] = -1
            if len(out) >= max_distinct_mults:
                return

    backtrack(0)
    return out


def verify_cohom(g: Graph, h: Graph, f: tuple[int, ...]) -> bool:
    if len(f) != g.n or any(w < 0 or w >= h.n for w in f):
        return False
    for u in range(g.n):
        for v in range(u + 1, g.n):
            if not g.adj[u, v]:
                if f[u] == f[v] or h.adj[f[u], f[v]]:
                    return False
    return True


def main() -> None:
    graphs = build_graphs()
    base_names = [
        "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
        "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar",
        "Cbar7_sq_K1",
    ]
    print("=== Graph inventory & Lovasz theta (CLARABEL) ===")
    for name in base_names:
        g = graphs[name]
        th, _, rec = lovasz_theta_weighted(g, np.ones(g.n))
        m_is = maximal_independent_sets(g)
        m_cl = maximal_cliques(g)
        alpha = max(len(s) for s in m_is)
        omega = max(len(s) for s in m_cl)
        print(
            f"{name:12s} n={g.n:2d} alpha={alpha} omega={omega} "
            f"#MIS={len(m_is):3d} #MC={len(m_cl):3d} "
            f"theta(Gbar)={th:.10f} n/theta(Gbar)={g.n/th:.10f} min_eig={rec['min_primal_eig']:.2e}"
        )

    print("\n=== Co-homomorphism poset (small base graphs) ===")
    edges = []
    for a in base_names:
        for b in base_names:
            if a == b:
                continue
            ga, gb = graphs[a], graphs[b]
            if ga.n > 10 and gb.n > 10:
                continue
            maps = find_cohom_maps(ga, gb, limit=1)
            if maps:
                assert verify_cohom(ga, gb, maps[0])
                edges.append((a, b, maps[0]))
                print(f"  {a:12s} <= {b:12s}  f={list(maps[0])}")


if __name__ == "__main__":
    main()
