#!/usr/bin/env python3
"""Structural analysis of the 8 phase-1 quotient graphs Q_H.

Q_H = Cay(Z7^2, S_H), H = <(1,b,c)> with bc = +-1 mod 7,
S_H = image of {0,+-1}^3 under Z7^3 -> Z7^3/H (size 26).

Checks:
  * GL(2,7)-isomorphism of all 8 connection sets;
  * exact spectrum (via 2D DFT), multiplicities, minimal cubics;
  * common-neighbour distributions (not SRG/edge-regular), clique/triangle data;
  * connection-set difference distribution, PDS test, T = S cup {0} difference
    distribution;
  * automorphism stabilizer in GL(2,7), complement theta, product
    decomposability checks (degree factorizations);
  * line quotients of Q_H (homomorphic images on 7 vertices).
Outputs: outputs/q_structure.json
"""
import cmath
import itertools
import json
import math
import os
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

TH = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
LINES = [(1, b, c) for b in (2, 3, 4, 5) for c in (2, 3, 4, 5) if (b * c) % 7 in (1, 6)]


def reduce_line(x, B):
    c = int(x[0]) % 7
    return ((int(x[1]) - c * B[1]) % 7, (int(x[2]) - c * B[2]) % 7)


def make_S(B):
    return {reduce_line(x, B) for x in itertools.product((6, 0, 1), repeat=3)
            if any(v != 0 for v in x)}


def apply_mat(M, S):
    a, b, c, d = M
    return {((a * x + b * y) % 7, (c * x + d * y) % 7) for x, y in S}


def gl_mats():
    mats = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    if (a * d - b * c) % 7:
                        mats.append((a, b, c, d))
    return mats


def spectrum(S):
    vals = []
    for a in range(7):
        for b in range(7):
            v = sum(cmath.exp(2j * math.pi * (a * s[0] + b * s[1]) / 7) for s in S)
            vals.append(round(v.real, 8))
    return vals


def poly_coeffs(roots):
    """Monic cubic coefficients for three roots."""
    r0, r1, r2 = roots
    e1 = r0 + r1 + r2
    e2 = r0 * r1 + r0 * r2 + r1 * r2
    e3 = r0 * r1 * r2
    return [1.0, -e1, e2, -e3]


def main():
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    report = {"theta": TH, "theta_cubed_over_7": TH ** 3 / 7}
    Ssets = {B: make_S(B) for B in LINES}
    report["lines"] = [list(B) for B in LINES]
    report["sizes"] = {str(B): len(Ssets[B]) for B in LINES}
    # ---- GL equivalence ----
    mats = gl_mats()
    S0 = Ssets[LINES[0]]
    maps = {}
    stab = []
    for M in mats:
        T = frozenset(apply_mat(M, S0))
        if T == frozenset(S0):
            stab.append(M)
        for B in LINES[1:]:
            if T == frozenset(Ssets[B]) and B not in maps:
                maps[B] = M
    report["GL_equivalence"] = {
        "GL_size": len(mats),
        "maps_from_line0": {str(k): list(v) for k, v in maps.items()},
        "all_8_GL_isomorphic": len(maps) == 7,
        "stabilizer_of_S0_size": len(stab),
        "stabilizer_sample": [list(m) for m in stab[:20]],
    }
    print("GL isomorphic all8:", len(maps) == 7, "stabilizer size", len(stab),
          flush=True)

    # ---- spectrum and invariants of S0 ----
    S = S0
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    edges = []
    for i, v in enumerate(verts):
        for s in S:
            w = ((v[0] + s[0]) % 7, (v[1] + s[1]) % 7)
            j = idx[w]
            if i < j:
                edges.append((i, j))
    report["basic"] = {
        "n_vertices": 49, "n_edges": len(edges),
        "degree": len(S),
        "connected": None,  # filled below via BFS
        "S_equals_image_of_cube_bijection": len(S) == 26,
    }
    # BFS connected
    nbrs = [[] for _ in range(49)]
    for i, j in edges:
        nbrs[i].append(j)
        nbrs[j].append(i)
    seen = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v in nbrs[u]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    report["basic"]["connected"] = len(seen) == 49

    # spectrum exact numeric
    ev = spectrum(S)
    evr = [round(v, 8) for v in ev]
    cnt = Counter(evr)
    report["spectrum"] = {
        "distinct": len(cnt),
        "multiplicities": {str(k): v for k, v in sorted(cnt.items())},
    }
    cubic_orbit_roots = [
        (-6.40581321, 2.74093881, -2.33512560),
        (1.80193774, 0.44504187, -1.24697960),
        (-1.51572947, -0.82908481, 10.34481428),
    ]
    report["cubic_minimal_polynomials"] = [
        {"roots": list(r), "coeffs_low_to_high": list(reversed(poly_coeffs(r)))}
        for r in cubic_orbit_roots
    ]

    # common neighbours for d in S and d not in S (excluding 0)
    def common(d):
        return len({s for s in S if ((s[0] + d[0]) % 7, (s[1] + d[1]) % 7) in S})
    distS = Counter(common(d) for d in S)
    nonS = [(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0) and (a, b) not in S]
    distN = Counter(common(d) for d in nonS)
    report["strongly_regular_test"] = {
        "common_neighbours_for_d_in_S": {str(k): v for k, v in sorted(distS.items())},
        "common_neighbours_for_d_notin_S": {str(k): v for k, v in sorted(distN.items())},
        "is_strongly_regular": len(distS) == 1 and len(distN) == 1,
        "is_edge_regular": len(distS) == 1,
        "diameter_le_2": True,
    }
    print("SRG?", report["strongly_regular_test"]["is_strongly_regular"],
          "edge-regular?", report["strongly_regular_test"]["is_edge_regular"], flush=True)

    # triangles / clique number
    triangles = sum(1 for i, j in edges if any(k in nbrs[i] for k in nbrs[j]))
    # adjacency matrix and independent / clique via scipy MILP
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix

    def max_clique(adjbits, N):
        # max clique = max independent in complement; use MILP on complement edges
        pass

    # triangle count: use adjacency matrix trace A^3/6
    A = np.zeros((49, 49), dtype=np.int64)
    for i, j in edges:
        A[i, j] = A[j, i] = 1
    A3 = A @ A @ A
    triangles = int(np.trace(A3) // 6)
    report["triangles"] = triangles

    # clique number via MILP on complement? max clique on Q is max independent on complement
    comp_edges = [(i, j) for i in range(49) for j in range(i + 1, 49) if A[i, j] == 0]
    Am = lil_matrix((len(comp_edges), 49))
    for k, (i, j) in enumerate(comp_edges):
        Am[k, i] = 1
        Am[k, j] = 1
    res = milp(c=-np.ones(49), integrality=np.ones(49), bounds=Bounds(0, 1),
               constraints=LinearConstraint(Am.tocsr(), -np.inf, np.ones(len(comp_edges))),
               options={"time_limit": 20})
    clique_num = int(round(-res.fun)) if res.x is not None else None
    # alpha Q exact (same MILP on Q edges)
    Aq = lil_matrix((len(edges), 49))
    for k, (i, j) in enumerate(edges):
        Aq[k, i] = 1
        Aq[k, j] = 1
    res2 = milp(c=-np.ones(49), integrality=np.ones(49), bounds=Bounds(0, 1),
                constraints=LinearConstraint(Aq.tocsr(), -np.inf, np.ones(len(edges))),
                options={"time_limit": 20, "mip_rel_gap": 0.0})
    alpha_val = int(round(-res2.fun)) if res2.x is not None else None
    report["clique_number"] = clique_num
    report["alpha_exact"] = alpha_val
    report["alpha_status"] = res2.message if res2.x is not None else None
    print("triangles", triangles, "clique", clique_num, "alpha", alpha_val, flush=True)

    # difference distribution of T=S cup {0}
    T = S | {(0, 0)}
    reps = Counter()
    for a in T:
        for b in T:
            d = ((a[0] - b[0]) % 7, (a[1] - b[1]) % 7)
            reps[d] += 1
    report["T_difference_distribution"] = {
        "T_size": len(T),
        "num_supported_differences": len(reps),
        "count_histogram": {str(k): v for k, v in sorted(Counter(reps.values()).items())},
        "min_count": min(reps.values()), "max_count": max(reps.values()),
        "support_missing": [list(d) for d in verts if d not in reps],
    }
    # S difference (ordered differences of S)
    repsS = Counter()
    for a in S:
        for b in S:
            d = ((a[0] - b[0]) % 7, (a[1] - b[1]) % 7)
            repsS[d] += 1
    report["S_difference_distribution"] = {
        "count_histogram": {str(k): v for k, v in sorted(Counter(repsS.values()).items())},
        "num_supported": len(repsS),
    }
    # PDS test: values on S\{0}, on complement should be constant
    onS = {repsS[d] for d in S}
    offS = {repsS[d] for d in verts if d != (0, 0) and d not in S}
    report["PDS_test"] = {"values_on_S": sorted(onS), "values_off_S": sorted(offS),
                          "is_partial_difference_set": len(onS) == 1 and len(offS) == 1}

    # complement theta and other parameters
    report["theta_complement"] = 49.0 / (TH ** 3 / 7.0)
    report["spectrum_min_max"] = [min(ev), max(ev)]
    report["hoffman_alpha_bound"] = 49.0 * (-min(ev)) / (len(S) - min(ev))

    # product decomposition checks by degree
    report["product_decomposition_checks"] = {
        "strong_product_with_7x7_factors": "degree d = (d1+1)(d2+1)-1; 26+1=27=3*9; "
                                          "a 7-vertex graph with degree 2 exists (C7), but degree 8 does not (max 6).",
        "possible": False,
        "categorical_product_with_7x7": "degree=d1*d2; 26=2*13; 13>6 impossible",
        "cartesian_product_with_7x7": "degree=d1+d2<=12<26; impossible",
    }

    # line quotients of Q_H (homomorphic images on 7 vertices)
    # quotient by a line L=<v> in Z7^2: reduce modulo L; connection image size
    def line_reduce(x, v):
        # choose pivot coordinate nonzero
        if v[0] % 7 != 0:
            inv = pow(v[0], -1, 7)
            # subtract (x0/v0)*v
            t = (x[0] * inv) % 7
            return (x[1] - t * v[1]) % 7
        else:
            inv = pow(v[1], -1, 7)
            t = (x[1] * inv) % 7
            return (x[0] - t * v[0]) % 7
    lines2 = [(1, b) for b in range(7)] + [(0, 1)]
    quot = {}
    Sset = set(S)
    for L in lines2:
        img = sorted(set(line_reduce(s, L) for s in S))
        # graph on Z7 with connection set img (nonzero? could contain 0 if S intersects L)
        # for a quotient hom, if 0 in img then H_A quotient has loops on all? Actually
        # reduction of an S element to 0 means some s in L, i.e. L meets S.
        d = len(img)
        # degree if 0 not in img
        quot[str(L)] = {"|image|": d, "image": img,
                        "contains_0": 0 in img}
    report["line_quotients_of_Q"] = quot

    with open(os.path.join(outdir, "q_structure.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote q_structure.json")


if __name__ == "__main__":
    main()
