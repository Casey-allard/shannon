#!/usr/bin/env python3
"""AC1: anatomy of the 'port channel' G_710 (baseR5 = I_tandon u X_tandon u 8 ports).

Standalone (no shared code with step18 scripts). Builds the C_7^5 strong-product
adjacency on the 710 vertices, then:
  * splits off isolated vertices and connected components;
  * classifies vertices as I-only / X-only / both / port;
  * checks bipartiteness of G[I'uX'] and finds a perfect matching (Konig => alpha);
  * for each component: |V|, alpha (CP-SAT exact), bipartite?, odd-cycle structure;
  * writes components to JSON for the capacity calculations (AC2).
"""
import json
import sys
from collections import deque

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, maximum_bipartite_matching
from ortools.sat.python import cp_model

ROOT = "/home/callard/shannon"
G710 = f"{ROOT}/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/g710_verts.txt"
B5 = f"{ROOT}/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json"
OUT = f"{ROOT}/research/06_socratic_steps/socratic_step19_blackboard/blackboard/asymptotic_constructor/ac1_components.json"


def idx_to_pt(i):
    return tuple((i // 7 ** j) % 7 for j in range(5))


def adjacent(u, v):
    for a, b in zip(u, v):
        d = abs(a - b) % 7
        if min(d, 7 - d) > 1:
            return False
    return u != v


def alpha_exact(nodes, edges, time_limit=120.0):
    m = cp_model.CpModel()
    x = {v: m.NewBoolVar(f"x{v}") for v in nodes}
    for u, v in edges:
        m.AddBoolOr([x[u].Not(), x[v].Not()])
    m.Maximize(sum(x.values()))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_workers = 8
    st = s.Solve(m)
    return int(s.ObjectiveValue()), int(s.BestObjectiveBound()), s.StatusName(st)


def main():
    with open(G710) as fh:
        pts = [tuple(int(t) for t in line.split()) for line in fh]
    assert len(pts) == 710 and len(set(pts)) == 710
    with open(B5) as fh:
        b5 = json.load(fh)
    I = {idx_to_pt(int(i)) for i in b5["I_tandon"]}
    X = {idx_to_pt(int(i)) for i in b5["X_tandon"]}
    S = set(pts)
    assert I <= S and X <= S, "decode convention mismatch"
    ports = S - I - X
    both = I & X
    print(f"|I|={len(I)} |X|={len(X)} |I&X|={len(both)} |ports|={len(ports)}")

    idx = {p: i for i, p in enumerate(pts)}
    A = np.zeros((710, 710), dtype=bool)
    for a in range(710):
        for b in range(a + 1, 710):
            if adjacent(pts[a], pts[b]):
                A[a, b] = A[b, a] = True
    for name, T in [("I", I), ("X", X)]:
        ti = [idx[v] for v in T]
        assert not A[np.ix_(ti, ti)].any(), f"{name} not independent"
    deg = A.sum(1)
    iso = [pts[i] for i in range(710) if deg[i] == 0]
    print(f"edges={int(A.sum()//2)} isolated={len(iso)} (all in I&X: {set(iso) <= both})")
    core_i = [i for i in range(710) if deg[i] > 0]
    Bi = [i for i in core_i if pts[i] not in ports]
    Ii = [i for i in Bi if pts[i] in I]
    Xi = [i for i in Bi if pts[i] in X]
    assert set(Ii).isdisjoint(Xi) and len(Ii) + len(Xi) == len(Bi)
    print(f"core |V|={len(core_i)} bipartite part |V|={len(Bi)} |I'|={len(Ii)} |X'|={len(Xi)} "
          f"(I' and X' independent => bipartite)")
    BM = csr_matrix(A[np.ix_(Ii, Xi)].astype(np.int8))
    mt = maximum_bipartite_matching(BM, perm_type="column")
    print(f"max matching I'-X' = {int((mt >= 0).sum())}")
    sub = A[np.ix_(core_i, core_i)]
    ncomp, lab = connected_components(csr_matrix(sub.astype(np.int8)), directed=False)
    comps = [[core_i[k] for k in range(len(core_i)) if lab[k] == c] for c in range(ncomp)]
    comps.sort(key=len, reverse=True)
    print(f"components of core: {ncomp}; sizes={[len(c) for c in comps][:30]}")
    out = []
    for ci, c in enumerate(comps):
        edges = [(u, v) for ii, u in enumerate(c) for v in c[ii + 1:] if A[u, v]]
        a, ub, st = alpha_exact(c, edges)
        pc = [pts[v] for v in c if pts[v] in ports]
        out.append({"id": ci, "n": len(c), "m": len(edges), "alpha": a, "alpha_ub": ub, "status": st,
                    "n_ports": len(pc), "nodes": [list(pts[v]) for v in c], "ports": [list(v) for v in pc],
                    "n_I": sum(pts[v] in I for v in c), "n_X": sum(pts[v] in X for v in c)})
        print(f" comp {ci}: n={len(c)} m={len(edges)} alpha={a} (ub {ub}, {st}) ports={len(pc)} "
              f"nI={out[-1]['n_I']} nX={out[-1]['n_X']}")
    for p in sorted(ports):
        nb = [pts[j] for j in np.nonzero(A[idx[p]])[0]]
        print(f" port {p}: deg_I={sum(v in I for v in nb)} deg_X={sum(v in X for v in nb)} "
              f"deg_ports={sum(v in ports for v in nb)}")
    with open(OUT, "w") as fh:
        json.dump({"components": out, "n_isolated": len(iso)}, fh)
    print("wrote", OUT)


if __name__ == "__main__":
    sys.exit(main())
