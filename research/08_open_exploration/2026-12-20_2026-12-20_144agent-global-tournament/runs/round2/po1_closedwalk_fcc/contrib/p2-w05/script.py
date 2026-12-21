#!/usr/bin/env python3
"""p2-w05 PO-1 final: exact rational refutation of global tensor closure of
P2-W04-CLOSEDWALK-FCC on G=H=C7, plus closure scan on the six base graphs.

Object (frozen Round-1 P2-W04-CLOSEDWALK-FCC):
  N(G)=I+A_G, c_j(v)=((N(G))^j)_{vv}, w_v=c4(v)^3*c5(v)^(-2.23),
  QSTAB(G)^circ = downconv{1_C : C clique},
  C(G) = D_{w(G)} QSTAB(G)^circ cap STAB(G)^circ,
  STAB(G)^circ = {b>=0 : sum_{v in I} b_v <= 1 for every independent I}.

Main result: for G=H=C7, the explicit rational vectors b,c below belong to
C(C7), while b tensor c is not in STAB(C7 boxtimes C7)^circ, hence not in
C(C7 boxtimes C7).  Therefore C(C7) tensor C(C7) is not a subset of
C(C7 boxtimes C7), violating Vrana tensor closure (C2).
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations
import itertools
import json
import math
from fractions import Fraction

import numpy as np
from scipy.spatial import HalfspaceIntersection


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


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def complement(A):
    C = (~A).copy()
    np.fill_diagonal(C, False)
    return C


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def closed_walk_weights(A):
    n = A.shape[0]
    N = A.astype(float) + np.eye(n)
    c4 = np.diag(np.linalg.matrix_power(N, 4)).round(9)
    c5 = np.diag(np.linalg.matrix_power(N, 5)).round(9)
    return c4 ** 3 * c5 ** (-2.23)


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


def qstab_vertices(A):
    """Vertices of QSTAB(G)={x>=0: x(C)<=1 for all cliques C}, via Qhull."""
    n = A.shape[0]
    cliques = [c for c in maximal_cliques(A) if c]
    hs = []
    for i in range(n):
        row = np.zeros(n)
        row[i] = -1.0
        hs.append(np.concatenate([row, [0.0]]))
    for C in cliques:
        row = np.zeros(n)
        row[list(C)] = 1.0
        hs.append(np.concatenate([row, [-1.0]]))
    interior = np.full(n, 1.0 / (2.0 * max(len(c) for c in cliques)))
    inter = HalfspaceIntersection(np.array(hs), interior)
    return inter.intersections


def c_corner_vertices(A):
    """Vertices of C(G)=D_w QSTAB(G)^circ cap STAB(G)^circ (Qhull)."""
    n = A.shape[0]
    w = closed_walk_weights(A)
    qv = qstab_vertices(A)
    mis = [c for c in maximal_cliques(complement(A)) if c]
    hs = []
    for i in range(n):
        row = np.zeros(n)
        row[i] = -1.0
        hs.append(np.concatenate([row, [0.0]]))
    for I in mis:
        row = np.zeros(n)
        row[list(I)] = 1.0
        hs.append(np.concatenate([row, [-1.0]]))
    for q in qv:
        row = q / w
        if np.linalg.norm(row) > 1e-12:
            hs.append(np.concatenate([row, [-1.0]]))
    interior = np.full(n, 1e-4 * float(np.min(w)))
    inter = HalfspaceIntersection(np.array(hs), interior)
    V = inter.intersections
    V[np.abs(V) < 1e-12] = 0.0
    return V, w


def scan_pair(gname, hname, ADJ, verts):
    A, B = ADJ[gname], ADJ[hname]
    VG, VH = verts[gname], verts[hname]
    m = B.shape[0]
    P = strong(A, B)
    mis = maximal_cliques(complement(P))
    rows = [[k // m for k in I] for I in mis]
    cols = [[k % m for k in I] for I in mis]
    best = -1.0
    best_info = None
    for idx, (ri, ci) in enumerate(zip(rows, cols)):
        W = VG[:, ri] @ VH[:, ci].T
        j = np.unravel_index(np.argmax(W), W.shape)
        val = float(W[j])
        if val > best:
            best = val
            best_info = (idx, int(j[0]), int(j[1]), mis[idx])
    # numerical tolerance: values within 1e-9 of 1 are boundary equalities, not strict violations
    strict = best > 1.0 + 1e-9
    return {
        "pair": f"{gname}_x_{hname}",
        "product_vertices": int(A.shape[0] * B.shape[0]),
        "num_maximal_independent_sets": len(mis),
        "max_weight": best,
        "max_minus_1": best - 1.0,
        "strict_violation": bool(strict),
        "argmax": None if best_info is None else {
            "b_vertex_index": best_info[1],
            "c_vertex_index": best_info[2],
            "independent_set": [[int(k) // m, int(k) % m] for k in best_info[3]],
        },
    }


# ---------------- exact rational certificate ----------------
def exact_certificate():
    # C7: c4=19, c5=51, w = 19^3 / 51^(223/100)
    lhs = (19 ** 3) ** 100 * 400 ** 100      # (19^3 * 400)^100
    rhs = 427 ** 100 * 51 ** 223
    w_gt_427_over_400 = bool(lhs > rhs)
    w_gt_1 = bool((19 ** 3) ** 100 > 51 ** 223)
    alpha = Fraction(27, 200)
    beta = Fraction(73, 100)
    b = [alpha, beta, beta, alpha, alpha, alpha, alpha]
    n = 7
    adj = [[(i - j) % 7 in (1, 6) for j in range(n)] for i in range(n)]
    mis = []
    for comb in itertools.combinations(range(n), 3):
        if all(not adj[i][j] for i, j in itertools.combinations(comb, 2)):
            mis.append(comb)
    stab_sums = [sum(b[v] for v in I) for I in mis]
    stab_ok = all(s <= 1 for s in stab_sums)
    # edge coefficients mu: b_v <= sum_{e incident v} mu_e, sum mu < w
    mu = [Fraction(27, 400), Fraction(53, 80), Fraction(27, 400),
          Fraction(27, 400), Fraction(27, 400), Fraction(27, 400), Fraction(27, 400)]
    coverage = [mu[(v - 1) % n] + mu[v] for v in range(n)]
    coverage_ok = all(coverage[v] == b[v] for v in range(n))
    sum_mu = sum(mu)
    sum_mu_ok = bool(sum_mu == Fraction(427, 400) and w_gt_427_over_400)
    I = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 1), (4, 5), (5, 3), (6, 5)]
    independent = True
    for (u, v), (up, vp) in itertools.combinations(I, 2):
        if ((u == up) or adj[u][up]) and ((v == vp) or adj[v][vp]):
            independent = False
    W = sum(b[u] * b[v] for u, v in I)
    return {
        "graphs": {"G": "C7", "H": "C7"},
        "w_C7_exact": "19^3 / 51^(223/100) = 6859 / 51^(223/100)",
        "w_integer_checks": {
            "w_gt_427_over_400": w_gt_427_over_400,
            "w_gt_1": w_gt_1,
            "certificate_inequality": "(19^3*400)^100 > 427^100 * 51^223",
        },
        "b": [str(x) for x in b],
        "c": [str(x) for x in b],
        "b_equals_c": True,
        "membership_STAB": {
            "maximal_independent_set_sums": [str(s) for s in stab_sums],
            "all_le_1": bool(stab_ok),
        },
        "membership_Dw_QSTAB": {
            "edge_coefficients_mu": [str(x) for x in mu],
            "vertex_coverages": [str(x) for x in coverage],
            "coverage_equals_b": bool(coverage_ok),
            "sum_mu": str(sum_mu),
            "sum_mu_lt_w": sum_mu_ok,
            "conclusion": "b_v = sum_{e incident v} mu_e and sum mu = 427/400 < w, so y=b/w=sum_e (mu_e/w) 1_e with total weight sum_e mu_e/w < 1; hence y is in downconv{1_edges}=QSTAB(C7)^circ.",
        },
        "independent_set_I": [list(x) for x in I],
        "I_is_independent_in_C7_strong_C7": bool(independent),
        "weight_exact": str(W),
        "weight_float": float(W),
        "strict_violation": bool(W > 1),
        "conclusion": "b,c in C(C7), but b tensor c violates STAB(C7 boxtimes C7)^circ (weight 40729/40000=1.018225>1), so b tensor c is NOT in C(C7 boxtimes C7).",
    }


def main():
    C5, C7 = cycle(5), cycle(7)
    Cb7 = complement(C7)
    ADJ = {"C5": C5, "C7": C7, "Cbar7": Cb7, "P6": path(6), "C9": cycle(9), "Pet": petersen()}
    verts = {}
    for name, A in ADJ.items():
        V, w = c_corner_vertices(A)
        verts[name] = V
    pairs = [("C5", "C5"), ("C5", "C7"), ("C5", "Cbar7"), ("C5", "P6"),
             ("C5", "C9"), ("C5", "Pet"), ("C7", "Cbar7"), ("C7", "P6"),
             ("C7", "C7"), ("Cbar7", "Cbar7"), ("Cbar7", "P6"), ("P6", "P6")]
    scan = [scan_pair(g, h, ADJ, verts) for g, h in pairs]
    out = {
        "agent": "p2-w05",
        "pod": "pod2_vrana",
        "subteam": "gadget_composition",
        "workstream": "PO-1",
        "verdict": "refuted",
        "claim": "For the frozen P2-W04-CLOSEDWALK-FCC corner, C(C7) tensor C(C7) is not contained in C(C7 boxtimes C7); a rational b=c in C(C7) and independent set I with weight 40729/40000>1 explicitly refute global tensor closure and Vrana axiom C2.",
        "exact_counterexample": exact_certificate(),
        "closure_scan_base_pairs": scan,
        "smallest_pair_note": "Among the six base graphs {C5,C7,Cbar7,P6,C9,Pet}, all scanned pairs with product order <=49 are listed. C7 x C7 is the unique strict violation found (max weight 1.018240169987); P6 x P6 and C7 x P6 hit the boundary value 1 within 4.5e-16 (roundoff equality, not strict). No pair with product order <49 scanned here exceeds 1+1e-9.",
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    raise SystemExit(main())
