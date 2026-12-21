#!/usr/bin/env python3
"""Probe 2: enumerate extreme points of C(G) for the small graphs, inspect."""
from __future__ import annotations

import itertools
import json
import numpy as np

import probe1 as p1


def corner_polytope_data(A, w):
    n = A.shape[0]
    cliques = [c for c in p1.maximal_cliques(A) if c]
    mis = [c for c in p1.maximal_cliques(p1.complement(A)) if c]
    m = len(cliques)
    # b_v = w_v * sum_{C ni v} y_C
    coef = np.zeros((n, m))  # b = coef @ y
    for j, C in enumerate(cliques):
        for v in C:
            coef[v, j] = w[v]
    # STAB rows: for each maximal independent I, sum_{v in I} b_v <=1 -> (sum_I coef) y <=1
    stab_rows = []
    for I in mis:
        row = coef[list(I), :].sum(axis=0)
        stab_rows.append(row)
    return cliques, mis, m, coef, np.array(stab_rows)


def enumerate_y_vertices(A, w, tol=1e-9, dedup=1e-8):
    n = A.shape[0]
    cliques, mis, m, coef, stab = corner_polytope_data(A, w)
    # constraints rows G y <= h  (only active boundary rows considered for vertex enumeration)
    Grows = []
    h = []
    for j in range(m):
        r = np.zeros(m)
        r[j] = 1.0  # y_j >= 0 -> -y_j <=0 active on y_j=0; boundary equation y_j=0
        Grows.append(r)
        h.append(0.0)
    Grows.append(np.ones(m))
    h.append(1.0)
    for row in stab:
        Grows.append(row)
        h.append(1.0)
    Grows = np.array(Grows)
    h = np.array(h)
    # all inequalities in <= form: Grows y <= h, with first m as y_j>=0 (yes y_j>=0 == -y_j<=0; but for boundary y_j=0 same equation r y=0)
    verts = []
    C = len(h)
    for comb in itertools.combinations(range(C), m):
        M = Grows[list(comb), :]
        if abs(np.linalg.det(M)) < 1e-12:
            continue
        y = np.linalg.solve(M, h[list(comb)])
        if np.min(y) < -1e-8:
            continue
        if np.sum(y) > 1.0 + 1e-8 or np.min(y) < -1e-8:
            continue
        if len(stab) and np.max(stab @ y) > 1.0 + 1e-8:
            continue
        y = np.maximum(y, 0.0)
        b = coef @ y
        # dedupe b (and y)
        dup = False
        for bb, yy in verts:
            if np.max(np.abs(bb - b)) < dedup and np.max(np.abs(yy - y)) < dedup:
                dup = True
                break
        if not dup:
            verts.append((b, y))
    verts.sort(key=lambda t: tuple(np.round(t[0], 9)))
    return verts, (cliques, mis, m, coef, stab)


def main():
    C5, C7 = p1.cycle(5), p1.cycle(7)
    graphs = {
        "K2": p1.complete_graph(2), "K3": p1.complete_graph(3),
        "P4": p1.path(4), "P6": p1.path(6),
        "C5": C5, "C7": C7, "Cbar7": p1.complement(C7),
    }
    for name, A in graphs.items():
        w, c4, c5 = p1.weights(A)
        verts, data = enumerate_y_vertices(A, w)
        cliques, mis, m, coef, stab = data
        print(f"=== {name}: n={A.shape[0]} #maxcliques={m} #MIS={len(mis)} #vertices(C)={len(verts)}")
        print("   cliques:", cliques, " MIS:", mis)
        print("   c4:", c4, " c5:", c5)
        for b, y in verts:
            print("   b=", np.round(b, 6).tolist(), " y=", np.round(y, 6).tolist())


if __name__ == "__main__":
    main()
