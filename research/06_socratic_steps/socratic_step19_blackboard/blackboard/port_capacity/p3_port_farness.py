"""For G_678: port clusters, local regions L_c = cluster ∪ N_X(cluster) ∪ N_X(N_I(cluster)),
pairwise farness (disjoint, non-adjacent, no shared I-neighbour), and degrees d = |N_X(i_p)|.
Feeds Theorem PC-1 (minrank >= alpha + ceil(k/2))."""
import json, itertools
import numpy as np
BASE = "/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic"
pts = np.loadtxt(f"{BASE}/g710_verts.txt", dtype=np.int64)
d = np.abs(pts[:, None, :] - pts[None, :, :]); d = np.minimum(d, 7 - d)
A = np.all(d <= 1, axis=2); np.fill_diagonal(A, False)
with open("g710_ports.json") as fh: J = json.load(fh)
P, I, X = J["ports"], set(J["I"]), set(J["X"])
NI = lambda S: {v for u in S for v in np.where(A[u])[0].tolist() if v in I}
NX = lambda S: {v for u in S for v in np.where(A[u])[0].tolist() if v in X}
# clusters = connected comps of port graph
clusters, seen = [], set()
for p in P:
    if p in seen: continue
    c = {p} | {q for q in P if A[p, q]}; seen |= c; clusters.append(sorted(c))
print("clusters", clusters)
L = []
for c in clusters:
    ic = NI(c)
    reg = set(c) | NX(c) | NX(ic)
    L.append(reg)
    print(f"cluster {c}: I-nbrs {sorted(ic)} d=|N_X(i)| {[int(sum(A[i][sorted(X)])) for i in sorted(ic)]} "
          f"N_X(ports) {[sorted(NX([p])) for p in c]} deg_I(x_p) {[int(sum(A[x][sorted(I)])) for p in c for x in sorted(NX([p]))]} |L|={len(reg)}")
far = np.zeros((len(L), len(L)), bool)
for a, b in itertools.combinations(range(len(L)), 2):
    La, Lb = sorted(L[a]), sorted(L[b])
    ok = not (L[a] & L[b]) and not A[np.ix_(La, Lb)].any() and not (NI(La) & NI(Lb))
    far[a, b] = far[b, a] = ok
print("pairwise far matrix:\n", far.astype(int))
best = max((S for r in range(len(L), 0, -1) for S in itertools.combinations(range(len(L)), r)
            if all(far[a, b] for a, b in itertools.combinations(S, 2))), key=len)
print("max pairwise-far cluster set:", best, "k =", len(best))
