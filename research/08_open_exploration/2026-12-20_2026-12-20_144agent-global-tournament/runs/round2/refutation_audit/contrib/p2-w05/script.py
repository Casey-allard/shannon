#!/usr/bin/env python3
"""p2-w05 independent refutation-audit reproduction.

1. Explicit homomorphisms certifying the four gate-v7 co-homomorphism relations:
      P3 <= Kbar_2 : hom bar(P3) -> bar(Kbar_2)=K2
      C4 <= Kbar_2 : hom bar(C4)=2K2 -> K2
      P6 <= Kbar_3 : hom bar(P6) -> K3
      P6 <= C7     : hom bar(P6) -> bar(C7)
2. Independent numerical LP recomputation of the P2-W04-CLOSEDWALK-FCC values
   involved in the four monotonicity failures (no import of any Round-1 evaluator).
3. Exact rational computation of the P2-W22-MS-QUAD-47 values:
      q(P6)=min_{x in Delta} x^T(I+(4/7)A)x = 61/201,
      phi(P6)=201/61 > 3=phi(Kbar_3), with exact KKT minimizer.
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations
import itertools
import json
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog


# ---------------- graph constructors ----------------
def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = True
    return A


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complement(A):
    C = (~A).copy()
    np.fill_diagonal(C, False)
    return C


def empty(n):
    return np.zeros((n, n), dtype=bool)


def maximal_cliques(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        bu, bc, u = -1, -1, ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > bc:
                bc, bu = cnt, v
            u &= ~b
        cand = P & ~nbr[bu] if bu >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def is_hom(dom, cod, mapping):
    """True iff mapping: V(dom)->V(cod) sends every edge of dom to an edge of cod."""
    n = dom.shape[0]
    if len(mapping) != n:
        return False
    if any(not (0 <= int(mapping[v]) < cod.shape[0]) for v in range(n)):
        return False
    edges = []
    ok = True
    for u, v in itertools.combinations(range(n), 2):
        if dom[u, v]:
            edges.append([u, v])
            if not cod[int(mapping[u]), int(mapping[v])]:
                ok = False
    return ok, edges


def homs():
    P3 = path(3)
    C4 = cycle(4)
    P6 = path(6)
    C7 = cycle(7)
    Kbar2 = empty(2)
    Kbar3 = empty(3)
    specs = [
        ("P3 <= Kbar_2", complement(P3), complement(Kbar2), [0, 0, 1],
         "0->0, 2->1, 1->0 (bar(P3) edge 0-2 maps to edge 0-1 of K2)"),
        ("C4 <= Kbar_2", complement(C4), complement(Kbar2), [0, 0, 1, 1],
         "bar(C4)=2K2 edges (0,2),(1,3); 0->0,2->1; 1->0,3->1"),
        ("P6 <= Kbar_3", complement(P6), complement(Kbar3), [0, 0, 1, 1, 2, 2],
         "colour classes {0,1},{2,3},{4,5} -> K3"),
        ("P6 <= C7", complement(P6), complement(C7), [0, 0, 2, 2, 4, 4],
         "bar(P6) -> bar(C7) via 0,1->0; 2,3->2; 4,5->4"),
    ]
    out = []
    for label, dom, cod, mp, note in specs:
        ok, edges = is_hom(dom, cod, mp)
        out.append({
            "relation": label,
            "hom_domain": f"bar({label.split(' <= ')[0]})",
            "hom_codomain": f"bar({label.split(' <= ')[1]})",
            "mapping": mp,
            "domain_edges": edges,
            "num_domain_edges": len(edges),
            "hom_verified": bool(ok),
            "note": note,
        })
    return out


# ---------------- independent W04 corner LP ----------------
def w04_phi(A):
    n = A.shape[0]
    N = A.astype(float) + np.eye(n)
    c4 = np.diag(np.linalg.matrix_power(N, 4)).round(9)
    c5 = np.diag(np.linalg.matrix_power(N, 5)).round(9)
    w = c4 ** 3 * c5 ** (-2.23)
    cliques = [c for c in maximal_cliques(A) if c]
    mis = [c for c in maximal_cliques(complement(A)) if c]
    m = len(cliques)
    nv = n + m + 1
    ir = n + m
    rows, rhs = [], []
    for v in range(n):
        row = np.zeros(nv)
        row[v] = -1.0
        row[ir] = 1.0
        rows.append(row)
        rhs.append(0.0)                      # r - b_v <= 0
        row = np.zeros(nv)
        row[v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[n + j] -= w[v]
        rows.append(row)
        rhs.append(0.0)                      # b_v <= w_v sum_{C ni v} lambda_C
    row = np.zeros(nv)
    row[n:n + m] = 1.0
    rows.append(row)
    rhs.append(1.0)                          # sum lambda_C <= 1
    for I in mis:
        row = np.zeros(nv)
        row[list(I)] = 1.0
        rows.append(row)
        rhs.append(1.0)                      # b(I) <= 1
    c = np.zeros(nv)
    c[ir] = -1.0
    res = linprog(c, A_ub=np.array(rows), b_ub=np.array(rhs),
                  bounds=[(0, None)] * n + [(0, None)] * m + [(None, None)], method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(1.0 / res.x[ir])


# ---------------- exact MS-QUAD q(G) via KKT support enumeration ----------------
def solve_linear(M, rhs):
    n = len(M)
    aug = [[Fraction(M[i][j]) for j in range(n)] + [Fraction(rhs[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for k in range(col, n):
            if aug[k][col] != 0:
                piv = k
                break
        if piv is None:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [x / pv for x in aug[col]]
        for k in range(n):
            if k != col and aug[k][col] != 0:
                f = aug[k][col]
                aug[k] = [aug[k][j] - f * aug[col][j] for j in range(n + 1)]
    return [aug[i][n] for i in range(n)]


def inv_matrix(M):
    n = len(M)
    cols = []
    for j in range(n):
        e = [0] * n
        e[j] = 1
        c = solve_linear(M, e)
        if c is None:
            return None
        cols.append(c)
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def ms_q_exact(A, t=Fraction(4, 7)):
    n = A.shape[0]
    E = {(i, j) for i in range(n) for j in range(n) if A[i, j]}
    cands = []
    for k in range(1, n + 1):
        for S in itertools.combinations(range(n), k):
            M = [[Fraction(1) if i == j else (t if (S[i], S[j]) in E else Fraction(0))
                  for j in range(k)] for i in range(k)]
            Mi = inv_matrix(M)
            if Mi is None:
                continue
            y = [sum(Mi[i][j] for j in range(k)) for i in range(k)]
            ssum = sum(y)
            if ssum <= 0:
                continue
            x = [yi / ssum for yi in y]
            if any(xi < 0 for xi in x):
                continue
            q = Fraction(1, 1) / ssum
            cands.append((q, S, x))
    cands.sort(key=lambda z: z[0])
    q, S, x = cands[0]
    full = [Fraction(0)] * n
    for idx, v in enumerate(S):
        full[v] = x[idx]
    return q, full, len(cands)


def main():
    hom_out = homs()

    C7 = cycle(7)
    Cb7 = complement(C7)
    P6 = path(6)
    P3 = path(3)
    C4 = cycle(4)
    Kbar2, Kbar3 = empty(2), empty(3)
    w04_graphs = {"Kbar_2": Kbar2, "Kbar_3": Kbar3, "P3": P3, "C4": C4,
                  "P6": P6, "C7": C7, "C5": cycle(5), "Cbar7": Cb7}
    w04 = {k: w04_phi(A) for k, A in w04_graphs.items()}
    w04_failures = {
        "P3_le_Kbar_2": {"phi_P3": w04["P3"], "phi_Kbar_2": w04["Kbar_2"],
                           "excess": w04["P3"] - w04["Kbar_2"], "violated": w04["P3"] > w04["Kbar_2"] + 1e-12},
        "C4_le_Kbar_2": {"phi_C4": w04["C4"], "phi_Kbar_2": w04["Kbar_2"],
                           "excess": w04["C4"] - w04["Kbar_2"], "violated": w04["C4"] > w04["Kbar_2"] + 1e-12},
        "P6_le_Kbar_3": {"phi_P6": w04["P6"], "phi_Kbar_3": w04["Kbar_3"],
                           "excess": w04["P6"] - w04["Kbar_3"], "violated": w04["P6"] > w04["Kbar_3"] + 1e-12},
        "P6_le_C7": {"phi_P6": w04["P6"], "phi_C7": w04["C7"],
                       "excess": w04["P6"] - w04["C7"], "violated": w04["P6"] > w04["C7"] + 1e-12},
        "Cbar7_le_C5": {"phi_Cbar7": w04["Cbar7"], "phi_C5": w04["C5"],
                          "excess": w04["Cbar7"] - w04["C5"], "violated": w04["Cbar7"] > w04["C5"] + 1e-12},
        "C5_le_C7": {"phi_C5": w04["C5"], "phi_C7": w04["C7"],
                       "excess": w04["C5"] - w04["C7"], "violated": w04["C5"] > w04["C7"] + 1e-12},
    }

    ms = {}
    for name, A in (("Kbar_2", Kbar2), ("Kbar_3", Kbar3), ("P3", P3), ("C4", C4),
                    ("P6", P6), ("C7", C7), ("C5", cycle(5)), ("Cbar7", Cb7)):
        q, x, ncand = ms_q_exact(A)
        ms[name] = {
            "q_exact": str(q),
            "phi_exact": str(Fraction(1, 1) / q),
            "q_float": float(q),
            "phi_float": float(Fraction(1, 1) / q),
            "minimizer_x": [str(xi) for xi in x],
            "num_KKT_candidates": ncand,
        }
    ms_failures = {
        "P3_le_Kbar_2": {"phi_P3": ms["P3"]["phi_exact"], "phi_Kbar_2": ms["Kbar_2"]["phi_exact"],
                           "violated": Fraction(ms["P3"]["phi_exact"]) > Fraction(ms["Kbar_2"]["phi_exact"])},
        "C4_le_Kbar_2": {"phi_C4": ms["C4"]["phi_exact"], "phi_Kbar_2": ms["Kbar_2"]["phi_exact"],
                           "violated": Fraction(ms["C4"]["phi_exact"]) > Fraction(ms["Kbar_2"]["phi_exact"])},
        "P6_le_Kbar_3": {"phi_P6": ms["P6"]["phi_exact"], "phi_Kbar_3": ms["Kbar_3"]["phi_exact"],
                           "excess_exact": str(Fraction(ms["P6"]["phi_exact"]) - Fraction(ms["Kbar_3"]["phi_exact"])),
                           "excess_float": float(Fraction(ms["P6"]["phi_exact"]) - Fraction(ms["Kbar_3"]["phi_exact"])),
                           "violated": Fraction(ms["P6"]["phi_exact"]) > Fraction(ms["Kbar_3"]["phi_exact"])},
        "P6_le_C7": {"phi_P6": ms["P6"]["phi_exact"], "phi_C7": ms["C7"]["phi_exact"],
                       "excess_exact": str(Fraction(ms["P6"]["phi_exact"]) - Fraction(ms["C7"]["phi_exact"])),
                       "violated": Fraction(ms["P6"]["phi_exact"]) > Fraction(ms["C7"]["phi_exact"])},
        "Cbar7_le_C5": {"phi_Cbar7": ms["Cbar7"]["phi_exact"], "phi_C5": ms["C5"]["phi_exact"],
                          "violated": Fraction(ms["Cbar7"]["phi_exact"]) > Fraction(ms["C5"]["phi_exact"])},
        "C5_le_C7": {"phi_C5": ms["C5"]["phi_exact"], "phi_C7": ms["C7"]["phi_exact"],
                       "violated": Fraction(ms["C5"]["phi_exact"]) > Fraction(ms["C7"]["phi_exact"])},
    }

    out = {
        "agent": "p2-w05",
        "pod": "pod2_vrana",
        "workstream": "refutation_audit",
        "gate_version_targeted": "2026-12-20-v7",
        "explicit_cohom_homomorphisms": hom_out,
        "W04_CLOSEDWALK_FCC": {
            "computed_values": w04,
            "cohom_checks": w04_failures,
            "v7_failed_checks": [k for k, v in w04_failures.items() if v["violated"]],
        },
        "MS_QUAD_47": {
            "exact_values": ms,
            "cohom_checks": ms_failures,
            "v7_failed_checks": [k for k, v in ms_failures.items() if v["violated"]],
        },
        "summary": {
            "all_four_homs_verified": all(h["hom_verified"] for h in hom_out),
            "W04_fails_four_v7_cohom_checks": sum(v["violated"] for v in w04_failures.values()) == 4
                and all(w04_failures[k]["violated"] for k in ("P3_le_Kbar_2", "C4_le_Kbar_2", "P6_le_Kbar_3", "P6_le_C7")),
            "MS_fails_only_P6_le_Kbar_3": [k for k, v in ms_failures.items() if v["violated"]] == ["P6_le_Kbar_3"],
        },
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    raise SystemExit(main())
