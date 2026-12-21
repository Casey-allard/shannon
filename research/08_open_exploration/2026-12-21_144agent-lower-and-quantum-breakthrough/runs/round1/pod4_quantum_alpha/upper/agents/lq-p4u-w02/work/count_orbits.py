#!/usr/bin/env python3
"""Count degree<=4 moment orbits under S_m x Aut(C7^2), trace-cyclic + conj."""
import itertools, time, json
import numpy as np

N = 49
VERTS = [(x, y) for x in range(7) for y in range(7)]
VIDX = {v: i for i, v in enumerate(VERTS)}

def norm7(x):
    return min(x % 7, (-x) % 7)

CLOSED = np.zeros((N, N), dtype=bool)
for i, (x1, y1) in enumerate(VERTS):
    for j, (x2, y2) in enumerate(VERTS):
        dx, dy = (x2 - x1) % 7, (y2 - y1) % 7
        if max(norm7(dx), norm7(dy)) <= 1:
            CLOSED[i, j] = True

# D4 linear maps on Z7^2 (stabilizer of vertex 0)
D4 = []
for s1 in (1, -1):
    for s2 in (1, -1):
        for sw in (0, 1):
            mp = []
            for (x, y) in VERTS:
                if sw:
                    xx, yy = (s1 * y) % 7, (s2 * x) % 7
                else:
                    xx, yy = (s1 * x) % 7, (s2 * y) % 7
                mp.append(VIDX[(xx, yy)])
            D4.append(tuple(mp))
D4 = sorted(set(D4))
assert len(D4) == 8

# translation table T[a][b] = b - a
TRANS = np.zeros((N, N), dtype=np.int16)
for a, (xa, ya) in enumerate(VERTS):
    for b, (xb, yb) in enumerate(VERTS):
        TRANS[a, b] = VIDX[((xb - xa) % 7, (yb - ya) % 7)]
TRANS = TRANS.tolist()
D4L = [list(m) for m in D4]

def canon_vertex_tuple(vs):
    v0 = vs[0]
    tr = [TRANS[v0][x] for x in vs]
    best = None
    for mp in D4L:
        cand = tuple(mp[x] for x in tr)
        if best is None or cand < best:
            best = cand
    return best

def norm_partition(p):
    mp = {}
    out = []
    for x in p:
        if x not in mp:
            mp[x] = len(mp)
        out.append(mp[x])
    return tuple(out)

def partitions_rgs(k):
    """restricted growth strings of length k"""
    out = []
    def rec(cur, mx):
        if len(cur) == k:
            out.append(tuple(cur)); return
        for v in range(mx + 2):
            rec(cur + [v], max(mx, v))
    rec([0], 0)
    if k == 1:
        return [(0,)]
    return out

def vertex_orbits(k):
    """Aut-orbits of ordered k-tuples, represented canonically with first vertex 0."""
    if k == 1:
        return {canon_vertex_tuple((0,))}
    reps = set()
    for tail in itertools.product(range(N), repeat=k - 1):
        vs = (0,) + tail
        reps.add(canon_vertex_tuple(vs))
    return reps

def analyze(k, zero_filter=True, verbose=True):
    t0 = time.time()
    vreps = sorted(vertex_orbits(k))
    t1 = time.time()
    Pats = partitions_rgs(k)
    orbits = {}
    # key: (normalized partition, canonical vertex tuple)
    for P in Pats:
        for vr in vreps:
            # canonicalize combined orbit over cyclic rotations and message relabeling
            best = None
            for r in range(k):
                Pr = norm_partition(P[r:] + P[:r])
                vv = vr[r:] + vr[:r]
                cv = canon_vertex_tuple(vv)
                if zero_filter:
                    z = False
                    for j in range(k):
                        a = j
                        b = (j + 1) % k
                        if Pr[a] != Pr[b] and CLOSED[cv[a], cv[b]]:
                            z = True
                            break
                    if z:
                        continue
                key = (Pr, cv)
                if best is None or key < best:
                    best = key
            if best is not None and best not in orbits:
                orbits[best] = (best[0], best[1], best[1][0])
    t2 = time.time()
    # reversal pairing: reverse word
    keyset = set(orbits.keys())
    # build map from all rotations to key for lookup
    def key_of(P, vs):
        # canonicalize arbitrary tuple under rotation+D4? here vs is vertex tuple
        # Need find its normalized key (it should be a representative canonical vertex tuple after translate?).
        # brute over rotations and D4/Aut
        best = None
        for r in range(k):
            Pr = norm_partition(P[r:] + P[:r])
            vv = vs[r:] + vs[:r]
            cv = canon_vertex_tuple(vv)
            key = (Pr, cv)
            if key in keyset and (best is None or key < best):
                best = key
        return best
    # easier: canonical key of reversed representative using full search over rotations
    rev_map = {}
    for key in keyset:
        P, cv, _ = orbits[key]
        # reverse positions
        Pr = norm_partition(P[::-1])
        vr = cv[::-1]
        # find key under cyclic/aut equivalence
        found = None
        for r in range(k):
            Q = norm_partition(Pr[r:] + Pr[:r])
            vv = vr[r:] + vr[:r]
            c2 = canon_vertex_tuple(vv)
            kk = (Q, c2)
            if kk in keyset:
                found = kk
                break
        assert found is not None, (k, key)
        rev_map[key] = found
    # verify involution
    for a, b in rev_map.items():
        assert rev_map[b] == a
    nself = sum(1 for a, b in rev_map.items() if a == b)
    npair = (len(keyset) - nself) // 2
    nreal = nself + 2 * npair
    if verbose:
        print(f"k={k}: vertex_orbits={len(vreps)} ({t1-t0:.2f}s), cyclic+Aut nonzero moment orbits={len(keyset)} ({t2-t1:.2f}s), reversal-paired={npair}, self-reciprocal={nself}, real params={nreal}")
    return {"k": k, "vertex_orbits": len(vreps), "orbits": len(keyset), "npair": npair, "nself": nself, "nreal": nreal}

if __name__ == "__main__":
    out = {}
    t0 = time.time()
    for k in (1, 2, 3, 4):
        out[k] = analyze(k)
    print("total nonzero real params k<=4:", 1 + sum(out[k]["nreal"] for k in (1, 2, 3, 4)))
    print("time", time.time() - t0)
    with open(__file__.replace("count_orbits.py", "../outputs/orbit_counts.json"), "w") as f:
        json.dump(out, f, indent=2)
