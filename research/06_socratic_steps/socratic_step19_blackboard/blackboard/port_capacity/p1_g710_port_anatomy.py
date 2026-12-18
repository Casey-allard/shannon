"""Port anatomy of G_710 (read-only inputs). Independent code: rebuilds adjacency from coordinates.
Checks: isolated overlap, bipartite core, port types, triangles through ports, Lemma A obstruction."""
import json
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

BASE = "/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic"
pts = np.loadtxt(f"{BASE}/g710_verts.txt", dtype=np.int64)
with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json") as fh:
    b5 = json.load(fh)
def enc(p): return int(sum(int(p[j]) * 7**j for j in range(5)))
pos = {enc(p): i for i, p in enumerate(pts)}
I = {pos[int(x)] for x in b5["I_tandon"] if int(x) in pos}
X = {pos[int(x)] for x in b5["X_tandon"] if int(x) in pos}
n = len(pts)
d = np.abs(pts[:, None, :] - pts[None, :, :]); d = np.minimum(d, 7 - d)
A = np.all(d <= 1, axis=2); np.fill_diagonal(A, False)
deg = A.sum(1)
print("n", n, "|I|", len(I), "|X|", len(X), "|I&X|", len(I & X))
for S, nm in [(I, "I"), (X, "X")]:
    L = sorted(S); assert not A[np.ix_(L, L)].any(), nm
iso = set(np.where(deg == 0)[0].tolist())
P = sorted(set(range(n)) - I - X)
print("isolated", len(iso), "isolated == I&X:", iso == (I & X))
Ip, Xp = sorted(I - X), sorted(X - I)
B = A[np.ix_(Ip, Xp)]
mt = maximum_bipartite_matching(csr_matrix(B.astype(np.int8)), perm_type='column')
print("core |I'|=|X'|", len(Ip), len(Xp), "perfect matching size", int((mt >= 0).sum()))
Ipos = {v: k for k, v in enumerate(Ip)}; Xpos = {v: k for k, v in enumerate(Xp)}
info = []
for p in P:
    NI = [v for v in Ip if A[p, v]]; NX = [v for v in Xp if A[p, v]]; NP = [q for q in P if A[p, q]]
    tri = [(i, x) for i in NI for x in NX if A[i, x]]
    # 5-cycles p-i-x'-i'-x-p : count length-3 paths i..x in the core
    info.append(dict(p=p, NI=NI, NX=NX, NP=NP, tri=len(tri), iso=bool(A[p][sorted(iso)].any()) if iso else False))
    print(f"port {p}: |N_I|={len(NI)} |N_X|={len(NX)} port-nbrs={NP} triangles={len(tri)}")
print("port-port edges", [(p, q) for p in P for q in P if p < q and A[p, q]])
obst = [r["p"] for r in info if len(r["NI"]) == 1 and len(r["NX"]) == 1 and not A[r["NI"][0], r["NX"][0]]]
print("Lemma-A obstructed (1,1)-ports with non-adjacent neighbours:", obst)
with open("g710_ports.json", "w") as fh:
    json.dump({"ports": P, "info": info, "I": Ip, "X": Xp, "iso": sorted(iso)}, fh)
from scipy.sparse.csgraph import connected_components
core_ids = sorted(set(range(n)) - iso)
ncomp, lab = connected_components(csr_matrix(A[np.ix_(core_ids, core_ids)].astype(np.int8)), directed=False)
sizes = np.bincount(lab)
print("G678 components:", ncomp, "sizes (desc):", sorted(sizes.tolist(), reverse=True)[:12])
cid = {v: lab[k] for k, v in enumerate(core_ids)}
print("port -> component size:", {p: int(sizes[cid[p]]) for p in P})
