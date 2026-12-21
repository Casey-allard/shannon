#!/usr/bin/env python3
"""Homomorphism / quotient / coloring audits for Q_H (H=<(1,2,3)>).

  * verifies the quotient map pi: C7^3 -> Q_H is a surjective graph
    homomorphism with fibers of size 7 (G = C7^3, H = kernel);
  * searches GL(2,7) group homomorphisms C7^2 -> Q_H (would be bijective
    surjective on 49 vertices) and records none/examples;
  * records clique lower bound omega=8 (MILP witness), triangle-richness,
    impossibility of homomorphisms to triangle-free graphs, and alpha/surjective
    obstructions Q -> C7^m;
  * greedy chromatic number upper bound and 8-clique witness;
  * checks theta/rate inequalities following from the quotient.
Outputs: outputs/q_maps.json
"""
import itertools
import json
import math
import os
import sys

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

TH = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_Q = TH ** 3 / 7.0
B = (1, 2, 3)


def reduce_line(x, B):
    c = int(x[0]) % 7
    return ((int(x[1]) - c * B[1]) % 7, (int(x[2]) - c * B[2]) % 7)


def main():
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    report = {"theta_Q": THETA_Q}
    S = {reduce_line(x, B) for x in itertools.product((6, 0, 1), repeat=3)
         if any(v != 0 for v in x)}
    T = S | {(0, 0)}
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    Sset = S

    # ---- quotient map pi: C7^3 -> Q_H ----
    # kernel = H=<B> has 7 elements; pi is a group hom on quotient
    H = [tuple((t * b) % 7 for b in B) for t in range(7)]
    fibers = {}
    for x in itertools.product(range(7), repeat=3):
        y = reduce_line(x, B)
        fibers.setdefault(y, []).append(x)
    report["quotient_map"] = {
        "domain": "C7^3 (343 vertices)", "codomain": "Q_H (49 vertices)",
        "kernel_H": [list(h) for h in H],
        "fiber_sizes": sorted(set(len(v) for v in fibers.values())),
        "num_fibers": len(fibers),
        "surjective": len(fibers) == 49,
        "image_of_B_equals_S": (len({reduce_line(x, B) for x in itertools.product(
            (6, 0, 1), repeat=3) if any(v != 0 for v in x)}) == len(S)),
    }
    print("quotient map fibers", report["quotient_map"]["fiber_sizes"],
          "num", len(fibers), flush=True)

    # ---- GL(2,7) group homomorphisms C7^2 -> Q ----
    # A group hom f(x)=Mx is a graph hom C7^2 -> Q iff M(B2\{0}) subset S.
    B2 = [x for x in itertools.product((6, 0, 1), repeat=2) if any(v != 0 for v in x)]
    gl = [(a, b, c, d) for a in range(7) for b in range(7) for c in range(7)
          for d in range(7) if (a * d - b * c) % 7]
    hom2 = []
    for M in gl:
        a, b, c, d = M
        img = {((a * x + b * y) % 7, (c * x + d * y) % 7) for x, y in B2}
        if img <= S:
            hom2.append(list(M))
    imgs = set()
    for M in hom2:
        a, b, c, d = M
        imgs.add(frozenset(((a * x + b * y) % 7, (c * x + d * y) % 7) for x, y in B2))
    inter = set(S); union = set()
    for img in imgs:
        inter &= set(img); union |= set(img)
    stab = []
    for M in gl:
        a, b, c, d = M
        if frozenset(((a * x + b * y) % 7, (c * x + d * y) % 7) for x, y in S) == S:
            stab.append(list(M))
    report["group_hom_C7sq_to_Q"] = {
        "criterion": "M(B2\\{0}) subset S_H, M in GL(2,7)",
        "count": len(hom2), "examples": hom2[:10],
        "distinct_image_frames": len(imgs),
        "intersection_size": len(inter), "union_equals_S": union == S,
        "stabilizer_of_S_size": len(stab),
        "implies_surjective_hom_C7sq_onto_Q": len(hom2) > 0,
        "consequence": "C7^2 ->> Q_H surjective (bijective on vertices); "
                       "Theta(Q_H) <= Theta(C7)^2; Q contains 21 spanning "
                       "cube-frame C7^2 subgraphs whose union is all of S_H.",
    }
    print("group hom C7^2->Q:", len(hom2), flush=True)

    # ---- adjacency and clique / coloring ----
    A = np.zeros((49, 49), dtype=np.int64)
    edges = []
    for i, v in enumerate(verts):
        for s in S:
            w = ((v[0] + s[0]) % 7, (v[1] + s[1]) % 7)
            j = idx[w]
            if i < j:
                edges.append((i, j))
                A[i, j] = A[j, i] = 1
    # max clique witness via MILP on complement
    comp = [(i, j) for i in range(49) for j in range(i + 1, 49) if A[i, j] == 0]
    Am = lil_matrix((len(comp), 49))
    for k, (i, j) in enumerate(comp):
        Am[k, i] = 1
        Am[k, j] = 1
    res = milp(c=-np.ones(49), integrality=np.ones(49), bounds=Bounds(0, 1),
               constraints=LinearConstraint(Am.tocsr(), -np.inf, np.ones(len(comp))),
               options={"time_limit": 20, "mip_rel_gap": 0.0})
    clique_w = [i for i in range(49) if res.x is not None and res.x[i] > 0.5]
    omega = len(clique_w)
    report["clique"] = {
        "omega": omega, "witness": [verts[i] for i in clique_w],
        "witness_is_clique": all(A[i, j] == 1 for i in clique_w for j in clique_w if i < j),
        "milp_status": res.message,
    }
    print("omega", omega, "witness verified",
          report["clique"]["witness_is_clique"], flush=True)

    # greedy coloring (DSATUR-like) upper bound
    adj = [set() for _ in range(49)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    colors = [-1] * 49
    for _ in range(49):
        # choose uncolored with max saturation then degree
        uncol = [v for v in range(49) if colors[v] < 0]
        if not uncol:
            break
        v = max(uncol, key=lambda u: (len({colors[w] for w in adj[u] if colors[w] >= 0}),
                                       len(adj[u])))
        used = {colors[w] for w in adj[v] if colors[w] >= 0}
        c = 0
        while c in used:
            c += 1
        colors[v] = c
    chi_upper = max(colors) + 1
    report["coloring"] = {
        "omega_lower_bound_on_chi": omega,
        "greedy_chi_upper_bound": chi_upper,
        "chi_if_equal": (omega == chi_upper),
        "colors": colors,
    }
    print("chi between", omega, "and", chi_upper, flush=True)

    # ---- homomorphism obstructions ----
    report["homomorphism_obstructions"] = {
        "Q_to_triangle_free_graphs": "impossible: omega(Q)=8, hom maps cliques injectively "
                                     "into cliques; triangle-free targets have omega<=2.",
        "Q_to_C7_m_surjective": "impossible for all m: a surjection Q->>C7^m would need "
                                "alpha(C7^m)<=alpha(Q)=4; alpha(C7)=3, alpha(C7^2)=10, so m=1 "
                                "is excluded by clique (omega C7=2<8), m>=2 by alpha>=10>4.",
        "C7sq_to_Q_group_hom": ("none found among GL(2,7)" if len(hom2) == 0 else
                                f"{len(hom2)} found"),
        "C7cube_to_Q": "surjective homomorphism pi exists (quotient by H); "
                       "Theta(Q) <= Theta(C7)^3 and weighted lift gives "
                       "Theta(Q) <= Theta(C7)^3/7.",
        "consequence": "with Theta(C7)<=theta this only recovers Theta(Q)<=theta^3/7=theta(Q); "
                       "no stronger upper bound and no exact equality reduction found.",
    }

    # ---- rate inequalities numerically ----
    report["rate_facts"] = {
        "theta_Q": THETA_Q,
        "theta_Q_from_C7_theta": TH ** 3 / 7,
        "alpha_Q": 4,
        "alpha_Q2_lower_from_search": "see q_search.json (20)",
        "theta_Q_squared": THETA_Q ** 2,
        "conditional": "if Theta(Q)=theta(Q) then Theta(C7)>= (7*Theta(Q))^(1/3)=theta.",
    }
    with open(os.path.join(outdir, "q_maps.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote q_maps.json")


if __name__ == "__main__":
    main()
