#!/usr/bin/env python3
"""Exploration: vertex orbits under Aut(C7^2), message patterns, cyclic orbit counts."""
from itertools import product

N = 7
D4 = []
for s1 in (1, -1):
    for s2 in (1, -1):
        for sw in (0, 1):
            D4.append((s1, s2, sw))


def act_vec(g, v):
    s1, s2, sw = g
    a, b = v
    if sw:
        return ((s2 * b) % N, (s1 * a) % N)
    return ((s1 * a) % N, (s2 * b) % N)


def canon_orbit_k(tup):
    """Aut-orbit id of ordered k-tuple of vertices: translate tup[0] to 0, canonicalize under D4."""
    if len(tup) == 1:
        return ()
    v0 = tup[0]
    diffs = [((v[0] - v0[0]) % N, (v[1] - v0[1]) % N) for v in tup[1:]]
    best = None
    for g in D4:
        cand = tuple(act_vec(g, d) for d in diffs)
        if best is None or cand < best:
            best = cand
    return best


def build_vertex_orbits(k):
    """Return list of representative tuples, id map keyed by (k-1)-diff canonical form."""
    reps = {}
    def get_id(vals):
        c = canon_orbit_k(vals)
        if c not in reps:
            reps[c] = vals
        return c
    if k == 1:
        return {(): ((0, 0),)}, [((0, 0),)]
    # enumerate differences in Z7^2 (k-1 copies); tuple = (0, d1, d2, ...)
    # tuple with first vertex 0: v0=(0,0), vi=diff_i
    diff_tuples = product([(a, b) for a in range(N) for b in range(N)], repeat=k - 1)
    for ds in diff_tuples:
        tup = ((0, 0),) + ds
        c = canon_orbit_k(tup)
        if c not in reps:
            reps[c] = tup
    keys = sorted(reps.keys())
    idmap = {c: i for i, c in enumerate(keys)}
    return idmap, [reps[c] for c in keys]


def confusable(u, v):
    dx = min((u[0] - v[0]) % N, (v[0] - u[0]) % N)
    dy = min((u[1] - v[1]) % N, (v[1] - u[1]) % N)
    return max(dx, dy) <= 1


def closure_tuple(tup):
    return tuple((v[0] % N, v[1] % N) for v in tup)


def set_partitions(k):
    """Restricted growth strings of length k (set partitions of positions 0..k-1)."""
    out = []

    def rec(pos, cur, mx):
        if pos == k:
            out.append(tuple(cur))
            return
        for val in range(mx + 2):
            if val > mx + 1:
                continue
            cur.append(val)
            rec(pos + 1, cur, max(mx, val))
            cur.pop()
    rec(0, [], -1)
    return out


def canon_pattern(p):
    # restricted growth is unique for a partition of ordered positions
    return tuple(p)


def rotate_tuple(t, r):
    return t[r:] + t[:r]


if __name__ == "__main__":
    for k in range(1, 5):
        idmap, reps = build_vertex_orbits(k)
        print("k", k, "Aut orbits on ordered vertex tuples:", len(reps))
        if k <= 3:
            # verify against old numbers
            pass
    # cyclic vertex orbits
    for k in range(1, 5):
        idmap, reps = build_vertex_orbits(k)
        V = len(reps)
        # map each vertex-orbit representative rotated -> orbit id
        rot_map = []
        for r in range(1, k):
            mp = []
            for tup in reps:
                rt = rotate_tuple(tup, r)
                mp.append(idmap[canon_orbit_k(rt)])
            rot_map.append(mp)
        # count C_k orbits on V ids
        seen = [False] * V
        norbs = 0
        for i in range(V):
            if seen[i]:
                continue
            norbs += 1
            stack = [i]
            seen[i] = True
            while stack:
                x = stack.pop()
                for r in range(1, k):
                    y = rot_map[r - 1][x]
                    if not seen[y]:
                        seen[y] = True
                        stack.append(y)
        print("k", k, "cyclic vertex orbits (CY-like):", norbs)
    # full word orbit counts per m
    for m in (2, 3, 4):
        tot = 0
        detail = {}
        for k in range(1, 5):
            idmap, reps = build_vertex_orbits(k)
            V = len(reps)
            pats = [p for p in set_partitions(k) if max(p) + 1 <= m]
            # rotation maps
            # pattern rotation: rotated word (a_r,...,a_{k-1},a_0,...): pattern values relabeled canonically
            def canon_rot_pattern(p, r):
                q = p[r:] + p[:r]
                # relabel by first appearance
                mp = {}
                out = []
                for v in q:
                    if v not in mp:
                        mp[v] = len(mp)
                    out.append(mp[v])
                return tuple(out)
            rot_v = []
            for r in range(1, k):
                rot_v.append([idmap[canon_orbit_k(rotate_tuple(tup, r))] for tup in reps])
            rot_p = []
            for r in range(1, k):
                rot_p.append([canon_rot_pattern(p, r) for p in pats])
            pidx = {p: i for i, p in enumerate(pats)}
            # states (pi, vi)
            states = [(pi, vi) for pi in range(len(pats)) for vi in range(V)]
            # zero product kill: using rep tuple
            survive = []
            for (pi, vi) in states:
                p = pats[pi]
                tup = reps[vi]
                killed = False
                for pos in range(k):
                    q = (pos + 1) % k
                    if p[pos] != p[q] and confusable(tup[pos], tup[q]):
                        killed = True
                        break
                survive.append(not killed)
            # group by orbits under rotation
            index = {s: i for i, s in enumerate(states)}
            seen = [False] * len(states)
            norb = 0
            nsurv = 0
            for si, s in enumerate(states):
                if seen[si]:
                    continue
                stack = [si]
                seen[si] = True
                orbit = []
                while stack:
                    x = stack.pop()
                    orbit.append(x)
                    pi, vi = states[x]
                    for r in range(1, k):
                        npi = pidx[rot_p[r - 1][pi]]
                        nvi = rot_v[r - 1][vi]
                        y = index[(npi, nvi)]
                        if not seen[y]:
                            seen[y] = True
                            stack.append(y)
                norb += 1
                if all(survive[x] for x in orbit):
                    nsurv += 1
                elif any(survive[x] for x in orbit):
                    raise RuntimeError("survival not rotation invariant")
            detail[k] = {"ordered_orbits": len(states), "necklace_orbits": norb, "surviving_necklace_orbits": nsurv}
            tot += nsurv
        print("m", m, detail, "total surviving necklaces k<=4:", tot)
