#!/usr/bin/env python3
# FS-1 tester: independent verification of the recorded Probe CS-4 Part C
# cohomomorphisms (stage37 reverse_engineering, probe_cs4_triangular_and_catalytic.py)
# and exhaustive check of all single-induced-C7 catalytic bounds on C7^2.
import json, math, itertools, sys
import numpy as np

N = 7
V2 = [(x, y) for x in range(N) for y in range(N)]
idx2 = {v: i for i, v in enumerate(V2)}

def cyc_adj(a, b):
    return min((a - b) % N, (b - a) % N) <= 1

def adj2(u, v):
    if u == v: return False
    return cyc_adj(u[0], v[0]) and cyc_adj(u[1], v[1])

adj = [[adj2(V2[i], V2[j]) for j in range(49)] for i in range(49)]
adjmask = [sum((1 << j) for j in range(49) if adj[i][j]) for i in range(49)]
closed = [(1 << i) | adjmask[i] for i in range(49)]

def verify_c7(H):
    """H: list of 7 vertex indices. Check induced C7 exactly."""
    s = set(H)
    if len(s) != 7: return False, 'size'
    degs = [sum(1 for j in H if adj[i][j]) for i in H]
    if any(d != 2 for d in degs): return False, ('deg', degs)
    # connectivity (7 vertices 2-regular => single C7 iff connected)
    seen = {H[0]}; stack = [H[0]]
    while stack:
        a = stack.pop()
        for b in H:
            if b not in seen and adj[a][b]:
                seen.add(b); stack.append(b)
    if len(seen) != 7: return False, 'disconnected'
    return True, 'ok'

record = {
  'axis_C7': [(t, 0) for t in range(7)],
  'diag_C7': [(t, t) for t in range(7)],
  'wave_C7': [(0,0),(1,1),(2,1),(3,2),(4,2),(5,1),(6,0)],
}

def indep_number(mask):
    """Exact alpha on induced subgraph given vertex bitmask (bitset branch & bound)."""
    # adjacency restricted
    verts = [i for i in range(49) if (mask >> i) & 1]
    k = len(verts)
    am = {}
    for i in verts:
        am[i] = adjmask[i] & mask
    best = [0]
    def bt(avail, cur):
        if cur + avail.bit_count() <= best[0]: return
        if avail == 0:
            if cur > best[0]: best[0] = cur
            return
        # choose vertex with largest degree in avail
        a = avail; v = -1; bd = -1
        while a:
            lb = a & -a; i = lb.bit_length()-1; a ^= lb
            d = (am[i] & avail).bit_count()
            if d > bd: bd = d; v = i
        opt = [v]
        # branch include v
        bt(avail & ~(1 << v) & ~am[v], cur + 1)
        # branch exclude v
        bt(avail & ~(1 << v), cur)
    bt(mask, 0)
    return best[0]

out = {}
for label, Hv in record.items():
    H = [idx2[v] for v in Hv]
    ok, msg = verify_c7(H)
    nmask = 0
    for i in H: nmask |= closed[i]
    rem = ((1 << 49) - 1) & ~nmask
    m = indep_number(rem)
    root = (1 + math.sqrt(1 + 4*m)) / 2
    out[label] = dict(induced_c7=ok, check=msg, verts=len(H), rem_verts=rem.bit_count(),
                      alpha_rem=m, poly_root=root, poly='x^2 - x - %d >= 0' % m)
    print(label, out[label])

# ---- exhaustive enumeration of all induced C7 subgraphs of C7^2 ----
# DFS, canonical by smallest vertex first and v1 < v6 (two orientations).
all_cycles = []
def dfs(path, avail):
    # path: induced path; at length 6 close the cycle by v6 adjacent to both ends.
    if len(path) == 6:
        v0 = path[0]; last = path[5]
        cand = adjmask[last] & adjmask[v0] & avail
        for x in path[1:5]:
            cand &= ~adjmask[x]
        cand &= ~((1 << (v0+1)) - 1)
        while cand:
            lb = cand & -cand; w = lb.bit_length()-1; cand ^= lb
            if path[1] < w:
                all_cycles.append(tuple(path) + (w,))
        return
    last = path[-1]
    cand = adjmask[last] & avail
    for x in path[:-1]:
        cand &= ~adjmask[x]
    cand &= ~((1 << (path[0]+1)) - 1)
    while cand:
        lb = cand & -cand; w = lb.bit_length()-1; cand ^= lb
        dfs(path + [w], avail & ~lb)

for s in range(49):
    # start with s, restrict neighbours > s; v1<v6 enforced at closure
    for nb in range(s+1, 49):
        if adj[s][nb]:
            dfs([s, nb], ((1 << 49) - 1) & ~(1 << s) & ~(1 << nb))
print('induced C7 count:', len(all_cycles))

from collections import Counter
cnt = Counter()
best = -1; best_H = None
for H in all_cycles:
    nmask = 0
    for i in H: nmask |= closed[i]
    rem = ((1 << 49) - 1) & ~nmask
    m = indep_number(rem)
    cnt[m] += 1
    if m > best: best = m; best_H = H
print('alpha(rem) distribution over all induced C7:', dict(sorted(cnt.items())))
print('best alpha_rem:', best, 'root:', (1+math.sqrt(1+4*best))/2)
if best_H is not None:
    print('best H:', [V2[i] for i in best_H])

out['all_induced_c7'] = dict(count=len(all_cycles), alpha_rem_histogram=dict(sorted(cnt.items())),
                             best_alpha_rem=best,
                             best_H=[list(V2[i]) for i in best_H] if best_H else None,
                             best_root=(1+math.sqrt(1+4*best))/2 if best>=0 else None)
out['theta'] = None
out['note'] = 'records recovered from stage37/reverse_engineering/probe_cs4_triangular_and_catalytic{,_out}.json'
with open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/fs1_probe_cs4_verify_out.json','w') as f:
    json.dump(out, f, indent=2)
print('wrote fs1_probe_cs4_verify_out.json')