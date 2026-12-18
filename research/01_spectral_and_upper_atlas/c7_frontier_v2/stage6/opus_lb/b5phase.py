#!/usr/bin/env python3
"""B_5(phi) phase-torus machinery (opus-lb-architect).
B_5: 382 points p_k = k*c0/382*7 in [0,7)^5 (7^5+1 = 44*382 Korobov resonance).
Rounding R_phi = floor(p + phi) mod 7; conflicts = pairs at cyclic L_inf <= 1; I(phi) = max independent subset."""
import itertools, math
import numpy as np

T5 = np.array([[0,0,0,0,-1],[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0]], dtype=np.int64)
B5_mat = 3*T5 + T5@T5 - T5@T5@T5 - T5@T5@T5@T5
B5_inv = np.round(382.0 * np.linalg.inv(B5_mat)).astype(np.int64)
c0 = B5_inv[:, 0]
KC = np.array([((k * c0) % 382) for k in range(382)], dtype=np.int64)  # integer coords mod 382
P = KC * (7.0 / 382.0)
W = np.array([2401, 343, 49, 7, 1])

def rounded(phi):
    return np.floor(P + np.asarray(phi)[None, :]).astype(int) % 7

def conflict_edges(R):
    d = np.abs(R[:, None, :] - R[None, :, :]) % 7
    close = np.all((d <= 1) | (d == 6), axis=2)
    np.fill_diagonal(close, False)
    i, j = np.nonzero(np.triu(close))
    return list(zip(i.tolist(), j.tolist()))

def mis_small(nodes, adj):
    """exact maximum independent set by branch and bound on a small graph; returns list of all optimal sets (capped)."""
    nodes = list(nodes)
    best = [0]; sols = []
    def rec(cand, chosen):
        if len(chosen) + len(cand) < best[0]:
            return
        if not cand:
            if len(chosen) > best[0]:
                best[0] = len(chosen); sols.clear()
            if len(chosen) == best[0] and len(sols) < 64:
                sols.append(list(chosen))
            return
        v = max(cand, key=lambda x: len(adj[x] & cand))
        if not (adj[v] & cand):
            rec(cand - {v}, chosen + [v]); return
        rec(cand - {v} - adj[v], chosen + [v])
        rec(cand - {v}, chosen)
    rec(set(nodes), [])
    return best[0], sols

def crystal(phi, choose=0):
    R = rounded(phi)
    E = conflict_edges(R)
    adj = {i: set() for i in range(382)}
    for i, j in E:
        adj[i].add(j); adj[j].add(i)
    # components
    seen = set(); keep = set(range(382)); total = 0; nalt = 1
    for s in range(382):
        if s in seen or not adj[s]:
            continue
        comp = set(); st = [s]
        while st:
            x = st.pop()
            if x in comp: continue
            comp.add(x); st.extend(adj[x] - comp)
        seen |= comp
        m, sols = mis_small(comp, adj)
        nalt *= len(sols)
        pick = sols[choose % len(sols)]
        keep -= comp; keep |= set(pick)
    ids = sorted(set((R[sorted(keep)] @ W).tolist()))
    return ids, len(E), nalt

if __name__ == '__main__':
    rng = np.random.default_rng(0)
    sizes = []
    for t in range(200):
        phi = rng.random(5) * 7
        ids, ne, nalt = crystal(phi)
        sizes.append(len(ids))
    import collections
    print("random-phase crystal sizes:", collections.Counter(sizes))
