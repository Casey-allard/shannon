#!/usr/bin/env python3
"""PO-1 / p3-w16: smallest-witness closure search for P2-W04-CLOSEDWALK-FCC.

Reproduces the exact P2-W04 corner
    N(G) = I + A_G,  c_j(v,G) = (N(G)^j)_{vv},
    w_v(G) = c4(v,G)^3 * c5(v,G)^(-2.23),
    C(G) = D_{w(G)} QSTAB(G)^circ  cap  STAB(G)^circ,
and tests C(G) (x) C(H) subset C(G boxtimes H) on the small graph family
{K2,K3,P4,P5,P6,C5,C7,Cbar7}.

Key exact reduction used here:
  - w is tensor-multiplicative on the strong product and QSTAB^circ is
    tensor-closed, so for b in C(G), c in C(H) the QSTAB-scaled part of
    membership of b (x) c in C(G boxtimes H) holds automatically.
  - Hence closure fails iff some b in C(G), c in C(H) and independent set I
    of G boxtimes H satisfy  sum_{(u,v) in I} b_u c_v > 1.
  - For fixed I the sum is bilinear, so its maximum over the polytopes
    C(G) x C(H) is attained at a pair of vertices.
  - C(G) itself is the polytope in b-space given by
        b >= 0,  sum_{v in I} b_v <= 1 (maximal independent sets I of G),
        sum_v (x_v / w_v) b_v <= 1 for every vertex x of QSTAB(G).

The script enumerates the vertices of QSTAB(G) and of C(G) numerically
(HalfspaceIntersection), then for each graph pair in increasing |V(G)|+|V(H)|
maximises the product weight over independent sets of G boxtimes H (HiGHS
MILP).  Any excess over 1 is then converted into an exact rational witness
by verify_witness.py.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error search_witness.py
"""
from __future__ import annotations

import json
import math
import sys
from itertools import combinations

import numpy as np
from scipy.optimize import LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix
from scipy.spatial import HalfspaceIntersection

A4 = 3.0
A5 = -2.23


# --------------------------------------------------------------------------
# graphs
# --------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complete(n: int) -> np.ndarray:
    A = np.ones((n, n), dtype=bool)
    np.fill_diagonal(A, False)
    return A


def complement(A: np.ndarray) -> np.ndarray:
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def all_cliques(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    out = []
    for mask in range(1, 1 << n):
        vs = tuple(i for i in range(n) if mask >> i & 1)
        if all(A[u, v] for i, u in enumerate(vs) for v in vs[i + 1:]):
            out.append(vs)
    return out


def maximal_indep(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    out = []
    for mask in range(1, 1 << n):
        vs = tuple(i for i in range(n) if mask >> i & 1)
        if not all(not A[u, v] for i, u in enumerate(vs) for v in vs[i + 1:]):
            continue
        if all(any(A[w, v] for v in vs) for w in range(n) if w not in vs):
            out.append(vs)
    return out


# --------------------------------------------------------------------------
# exact closed-walk counts and weights
# --------------------------------------------------------------------------
def closed_walks(A: np.ndarray) -> tuple[list[int], list[int]]:
    """Exact integer c4(v)=((I+A)^4)_vv and c5(v)=((I+A)^5)_vv."""
    n = A.shape[0]
    N = A.astype(np.int64) + np.eye(n, dtype=np.int64)
    P3 = N @ N @ N
    P4 = P3 @ N
    P5 = P4 @ N
    return [int(P4[i, i]) for i in range(n)], [int(P5[i, i]) for i in range(n)]


def weights(A: np.ndarray) -> tuple[np.ndarray, list[int], list[int]]:
    c4, c5 = closed_walks(A)
    w = np.array(
        [float(c4[i] ** 3) * float(c5[i]) ** A5 for i in range(len(c4))],
        dtype=np.float64,
    )
    return w, c4, c5


# --------------------------------------------------------------------------
# vertex enumeration
# --------------------------------------------------------------------------
def polytope_vertices(normals, offsets, interior) -> np.ndarray:
    H = np.hstack(
        [np.asarray(normals, dtype=np.float64), np.asarray(offsets, dtype=np.float64).reshape(-1, 1)]
    )
    hs = HalfspaceIntersection(H, np.asarray(interior, dtype=np.float64))
    out: list[np.ndarray] = []
    for v in hs.intersections:
        if all(np.max(np.abs(v - u)) > 1e-7 for u in out):
            out.append(np.asarray(v, dtype=np.float64))
    return np.array(out)


def qstab_vertices(A: np.ndarray) -> tuple[np.ndarray, list[tuple[int, ...]]]:
    """Vertices of QSTAB(G) = {x>=0: sum_{v in C} x_v <= 1 for all cliques C}."""
    n = A.shape[0]
    cliques = all_cliques(A)
    normals = []
    offsets = []
    for i in range(n):
        e = np.zeros(n)
        e[i] = -1.0
        normals.append(e)
        offsets.append(0.0)
    for C in cliques:
        a = np.zeros(n)
        for v in C:
            a[v] = 1.0
        normals.append(a)
        offsets.append(-1.0)
    maxc = max(len(C) for C in cliques)
    V = polytope_vertices(normals, offsets, (0.25 / maxc) * np.ones(n))
    return V, cliques


def corner_vertices(A: np.ndarray, w: np.ndarray) -> dict:
    """H-representation and vertices of C(G)."""
    n = A.shape[0]
    VQ, cliques = qstab_vertices(A)
    mis = maximal_indep(A)
    normals = []
    offsets = []
    for i in range(n):
        e = np.zeros(n)
        e[i] = -1.0
        normals.append(e)
        offsets.append(0.0)
    for I in mis:
        a = np.zeros(n)
        for v in I:
            a[v] = 1.0
        normals.append(a)
        offsets.append(-1.0)
    maxq = 0.0
    for x in VQ:
        if np.max(np.abs(x)) < 1e-12:
            continue
        a = x / w
        normals.append(a)
        offsets.append(-1.0)
        maxq = max(maxq, float(a.sum()))
    eps = min(0.25 / max(len(I) for I in mis), 0.25 / maxq)
    V = polytope_vertices(normals, offsets, eps * np.ones(n))
    H = np.hstack([np.asarray(normals), np.asarray(offsets).reshape(-1, 1)])
    viol = float(np.max(H @ np.hstack([V, np.ones((len(V), 1))]).T))
    return {
        "vertices": V,
        "normals": np.asarray(normals),
        "offsets": np.asarray(offsets),
        "max_h_violation": viol,
        "qstab_vertices": VQ,
        "cliques": cliques,
        "maximal_indep": mis,
    }


def phi_from_hrep(normals: np.ndarray, offsets: np.ndarray) -> float:
    """phi(G) = 1 / max_{b in C(G)} min_v b_v via LP."""
    n = normals.shape[1]
    # variables (b_1..b_n, t); maximise t
    c = np.zeros(n + 1)
    c[-1] = -1.0
    A_ub = np.hstack([normals, np.zeros((normals.shape[0], 1))])
    b_ub = -offsets
    rows = []
    for v in range(n):
        row = np.zeros(n + 1)
        row[v] = -1.0
        row[-1] = 1.0  # t - b_v <= 0
        rows.append(row)
    A_ub = np.vstack([A_ub, np.asarray(rows)])
    b_ub = np.concatenate([b_ub, np.zeros(n)])
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * n + [(None, None)], method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(1.0 / res.x[-1])


# --------------------------------------------------------------------------
# maximum weight independent set in a small graph
# --------------------------------------------------------------------------
def mwis(A: np.ndarray, weights_vec: np.ndarray) -> tuple[float, list[int]]:
    """Maximum weight independent set via HiGHS MILP (weights >= 0)."""
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    m = len(edges)
    Amat = lil_matrix((m, n), dtype=np.float64)
    for e, (i, j) in enumerate(edges):
        Amat[e, i] = 1.0
        Amat[e, j] = 1.0
    constraints = LinearConstraint(Amat.tocsr(), -np.inf, 1.0)
    res = milp(
        c=-np.asarray(weights_vec, dtype=np.float64),
        integrality=np.ones(n),
        bounds=(np.zeros(n), np.ones(n)),
        constraints=constraints,
        options={"presolve": True},
    )
    if not res.success:
        raise RuntimeError(f"MILP failed: {res.message}")
    x = np.round(res.x).astype(int)
    chosen = [i for i in range(n) if x[i] == 1]
    val = float(sum(float(weights_vec[i]) for i in chosen))
    return val, chosen


GRAPH_DEFS = {
    "K2": lambda: complete(2),
    "K3": lambda: complete(3),
    "P4": lambda: path(4),
    "P5": lambda: path(5),
    "P6": lambda: path(6),
    "C5": lambda: cycle(5),
    "C7": lambda: cycle(7),
    "Cbar7": lambda: complement(cycle(7)),
}


def main() -> int:
    max_total = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    graphs = {name: fn() for name, fn in GRAPH_DEFS.items()}
    corners = {}
    summary = {}
    for name, A in graphs.items():
        w, c4, c5 = weights(A)
        cv = corner_vertices(A, w)
        phi = phi_from_hrep(cv["normals"], cv["offsets"])
        corners[name] = {"A": A, "w": w, "c4": c4, "c5": c5, **cv}
        summary[name] = {
            "n": int(A.shape[0]),
            "c4": c4,
            "c5": c5,
            "w": [float(x) for x in w],
            "n_cliques": len(cv["cliques"]),
            "n_qstab_vertices": int(len(cv["qstab_vertices"])),
            "n_maximal_indep": len(cv["maximal_indep"]),
            "n_corner_vertices": int(len(cv["vertices"])),
            "max_h_violation": cv["max_h_violation"],
            "phi": phi,
        }
        print(
            f"[graph] {name:6s} n={summary[name]['n']} w={np.round(w, 6)} "
            f"|V(C)|={summary[name]['n_corner_vertices']} phi={phi:.10f}",
            flush=True,
        )

    names = list(GRAPH_DEFS)
    pairs = []
    for i, g in enumerate(names):
        for h in names[i:]:
            pairs.append((int(graphs[g].shape[0]) + int(graphs[h].shape[0]), g, h))
    pairs.sort()

    pair_results = []
    best = None
    for total, g, h in pairs:
        if total > max_total:
            continue
        Ag, Ah = corners[g]["A"], corners[h]["A"]
        Vg, Vh = corners[g]["vertices"], corners[h]["vertices"]
        P = strong_product(Ag, Ah)
        n_g, n_h = Ag.shape[0], Ah.shape[0]
        best_pair = {"max_excess": -1e9, "witness": None, "n_vertex_pairs": int(len(Vg) * len(Vh))}
        for ig, b in enumerate(Vg):
            for ih, c in enumerate(Vh):
                wvec = np.kron(b, c)  # index (u,v) -> u*n_h+v
                val, chosen = mwis(P, wvec)
                excess = val - 1.0
                if excess > best_pair["max_excess"]:
                    cells = [(int(k // n_h), int(k % n_h)) for k in chosen]
                    best_pair = {
                        "max_excess": float(excess),
                        "max_weight": float(val),
                        "witness": {
                            "g": g, "h": h,
                            "b_index": int(ig), "c_index": int(ih),
                            "b": [float(q) for q in b],
                            "c": [float(q) for q in c],
                            "independent_set_cells": cells,
                            "weight": float(val),
                        },
                        "n_vertex_pairs": int(len(Vg) * len(Vh)),
                    }
        pair_results.append(
            {
                "total_vertices": int(total),
                "g": g,
                "h": h,
                "n_vertex_pairs": best_pair["n_vertex_pairs"],
                "max_weight": best_pair.get("max_weight"),
                "max_excess": best_pair["max_excess"],
                "witness": best_pair["witness"],
            }
        )
        print(
            f"[pair] {g} x {h} (|V|={total}): max_weight={best_pair.get('max_weight'):.12g} "
            f"excess={best_pair['max_excess']:+.3e} ({best_pair['n_vertex_pairs']} vertex pairs)",
            flush=True,
        )
        if best is None and best_pair["max_excess"] > 1e-9:
            best = pair_results[-1]
            print(f"[FOUND] smallest-total violation at {g} x {h}, excess {best_pair['max_excess']:.6e}", flush=True)
            break

    result = {
        "family": names,
        "max_total_vertices_searched": max_total,
        "graphs": summary,
        "pair_results": pair_results,
        "first_violation": best,
    }
    print("RESULT_JSON_BEGIN")
    print(json.dumps(result, sort_keys=True))
    print("RESULT_JSON_END")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
