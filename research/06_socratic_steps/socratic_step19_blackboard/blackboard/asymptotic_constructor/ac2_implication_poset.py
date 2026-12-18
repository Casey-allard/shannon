#!/usr/bin/env python3
"""AC2: the implication poset of G_678 = (I' u X', perfect matching M) + 8 ports.

For a bipartite graph with perfect matching M, maximum independent sets choose one
endpoint per matching edge e=(i_e,x_e); choosing i_e forbids every x_f with i_e~x_f,
which forces i_f.  So the digraph D on matching edges with arc e->f iff i_e~x_f (f!=e)
has: max independent sets  <->  subsets U of edges closed under D (U = 'I-side' edges).
A port p adjacent to i_a and x_b (and nothing else in B) can join a max independent
set iff there is a closed U with b in U, a notin U, i.e. iff a is NOT reachable from b.

Prints SCC sizes of D, the condensation, the port attachments and reachability.
"""
import json
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching, connected_components, shortest_path

ROOT = "/home/callard/shannon"
G710 = f"{ROOT}/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/g710_verts.txt"
B5 = f"{ROOT}/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json"
OUT = f"{ROOT}/research/06_socratic_steps/socratic_step19_blackboard/blackboard/asymptotic_constructor/ac2_poset.json"


def dec(i):
    return tuple((i // 7 ** j) % 7 for j in range(5))


def adj(u, v):
    return u != v and all(min((a - b) % 7, (b - a) % 7) <= 1 for a, b in zip(u, v))


def main():
    with open(G710) as fh:
        pts = [tuple(int(t) for t in line.split()) for line in fh]
    with open(B5) as fh:
        b5 = json.load(fh)
    I = {dec(int(i)) for i in b5["I_tandon"]}
    X = {dec(int(i)) for i in b5["X_tandon"]}
    Ip = sorted(I - X)
    Xp = sorted(X - I)
    P = sorted(set(pts) - I - X)
    nI = len(Ip)
    A = np.array([[adj(u, v) for v in Xp] for u in Ip], dtype=np.int8)
    mt = maximum_bipartite_matching(csr_matrix(A), perm_type="column")
    assert (mt >= 0).all()
    # edge e: i_e = Ip[e], x_e = Xp[mt[e]]
    xpos = {int(mt[e]): e for e in range(nI)}  # column -> edge index
    Dm = np.zeros((nI, nI), dtype=np.int8)
    for e in range(nI):
        for col in np.nonzero(A[e])[0]:
            f = xpos[int(col)]
            if f != e:
                Dm[e, f] = 1
    print(f"matching edges={nI}, arcs in D={int(Dm.sum())}")
    ncc, lab = connected_components(csr_matrix(Dm), directed=True, connection="strong")
    sizes = np.bincount(lab)
    print(f"SCCs: {ncc}; size histogram: { {int(s): int((sizes == s).sum()) for s in np.unique(sizes)} }")
    # condensation DAG
    C = np.zeros((ncc, ncc), dtype=np.int8)
    for e, f in zip(*np.nonzero(Dm)):
        if lab[e] != lab[f]:
            C[lab[e], lab[f]] = 1
    dist = shortest_path(csr_matrix(Dm), directed=True, unweighted=True)
    # ports
    ports = []
    for p in P:
        nIa = [e for e in range(nI) if adj(p, Ip[e])]
        nXb = [xpos[c] for c in range(nI) if adj(p, Xp[c])]
        nP = [q for q in P if adj(p, q)]
        info = {"port": p, "I_edges": nIa, "X_edges": nXb, "port_nbrs": nP,
                "scc_I": [int(lab[e]) for e in nIa], "scc_X": [int(lab[e]) for e in nXb],
                "dist_X_to_I": [[float(dist[b, a]) for a in nIa] for b in nXb]}
        ports.append(info)
        print(f"port {p}: I-edges {nIa} (scc {info['scc_I']}, sizes {[int(sizes[lab[e]]) for e in nIa]}), "
              f"X-edges {nXb} (scc {info['scc_X']}), port-nbrs {nP}")
        print(f"    dist(b->a) = {info['dist_X_to_I']}")
    # longest chain in the condensation / number of DAG levels
    order = list(range(ncc))
    indeg = C.sum(0)
    lvl = np.zeros(ncc, dtype=int)
    from collections import deque
    q = deque([c for c in range(ncc) if indeg[c] == 0])
    indeg = indeg.copy()
    seen = 0
    while q:
        c = q.popleft()
        seen += 1
        for d in np.nonzero(C[c])[0]:
            lvl[d] = max(lvl[d], lvl[c] + 1)
            indeg[d] -= 1
            if indeg[d] == 0:
                q.append(d)
    assert seen == ncc
    print(f"condensation: {int(C.sum())} arcs, depth {int(lvl.max())+1}")
    big = np.argsort(-sizes)[:5]
    print("largest SCCs:", [(int(c), int(sizes[c]), int(lvl[c])) for c in big])
    with open(OUT, "w") as fh:
        json.dump({"Ip": Ip, "Xp": Xp, "match": [int(x) for x in mt], "scc": [int(x) for x in lab],
                   "ports": ports}, fh)


if __name__ == "__main__":
    sys.exit(main())
