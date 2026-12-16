#!/usr/bin/env python3
"""Classify the 980 optimal C7^2 codes under Aut(C7^2) x translations; additive structure & decomposability."""
import json, collections, itertools
import sp_common as C

OUT = C.SIT + '/05_optima_class_result.json'
F49 = C.Field(2).build()

def row_masks():
    out = []
    for m in range(1 << 7):
        if all(not ((m >> i) & 1 and (m >> ((i+1) % 7)) & 1) for i in range(7)): out.append(m)
    return out

def compat(a, b):
    for i in range(7):
        if (a >> i) & 1:
            for j in range(7):
                if (b >> j) & 1 and min((i-j) % 7, (j-i) % 7) <= 1: return False
    return True

def enumerate_980():
    masks = row_masks(); comp = {a: [b for b in masks if compat(a, b)] for a in masks}
    sols = []
    def dfs(rows):
        if len(rows) == 7:
            if compat(rows[-1], rows[0]) and sum(bin(x).count('1') for x in rows) == 10: sols.append(tuple(rows))
            return
        for b in (masks if not rows else comp[rows[-1]]): dfs(rows + [b])
    dfs([]); return sols

def translate(rows, dx, dy):
    out = [0]*7
    for x in range(7):
        m = rows[x]; nm = 0
        for y in range(7):
            if (m >> y) & 1: nm |= 1 << ((y+dy) % 7)
        out[(x+dx) % 7] = nm
    return tuple(out)

def reflect(rows, axis):
    if axis == 0: return tuple(rows[(-x) % 7] for x in range(7))
    out = []
    for m in rows:
        nm = 0
        for y in range(7):
            if (m >> y) & 1: nm |= 1 << ((-y) % 7)
        out.append(nm)
    return tuple(out)

def swap(rows):
    out = [0]*7
    for x in range(7):
        for y in range(7):
            if (rows[x] >> y) & 1: out[y] |= 1 << x
    return tuple(out)

def all_auto(s):
    res = set()
    for r1 in [0,1]:
        for r2 in [0,1]:
            t = s
            if r1: t = reflect(t, 0)
            if r2: t = reflect(t, 1)
            for sw in [0,1]:
                u = swap(t) if sw else t
                for dx in range(7):
                    for dy in range(7): res.add(translate(u, dx, dy))
    return res

def words_of(rows):
    return [(x,y) for x in range(7) for y in range(7) if (rows[x] >> y) & 1]

def inv(T):
    S = [F49.idx(t) for t in T]
    cc = collections.Counter(); cp = collections.Counter(); cd = collections.Counter()
    for a in S:
        for b in S:
            cc[F49.add(a,b)] += 1; cp[F49.mul(a,b)] += 1
            cd[F49.idx([(p-q) % 7 for p,q in zip(F49.T[a], F49.T[b])])] += 1
    return dict(k=len(S), sumset=len(cc), prodset=len(cp), diffset=len(cd), Eplus=sum(v*v for v in cc.values()), Etimes=sum(v*v for v in cp.values()))

def decompose(S, G):
    """Return all (A,B) with |A|,|B|>=2, A+B=S (unordered, modulo translation both)."""
    Sset = set(S)
    H = set(S)
    # translate S so 0 in S
    found = []
    S = sorted(S); Sset = set(S)
    n = len(S); idx = {s:i for i,s in enumerate(S)}
    # brute force all subsets A of S containing S[0]
    for mask in range(1, 1 << n):
        if not (mask & 1): continue
        A = [S[i] for i in range(n) if (mask >> i) & 1]
        if len(A) < 2 or len(A) > n-2: continue
        # B = intersection_{a in A} (S - a)  where sum = coordinatewise mod 7
        cand = None
        for a in A:
            sa = set(tuple((x-y) % 7 for x,y in zip(s, a)) for s in S)
            cand = sa if cand is None else (cand & sa)
        if not cand: continue
        # B candidates = cand; need A+B = S
        for b in cand:
            if all(tuple((x+y) % 7 for x,y in zip(a,b)) in Sset for a in A):
                B = sorted(b)
                if len(B) >= 2 and len(A)*len(B) >= n:
                    found.append((len(A), len(B)))
    return found[:20], len(found)

def main():
    sols = enumerate_980()
    # canonical translation orbit reps
    canon = {}
    for s in sols:
        c = min(translate(s, dx, dy) for dx in range(7) for dy in range(7))
        canon.setdefault(c, 0); canon[c] += 1
    reps = list(canon.keys())
    cls = {}
    for s in reps:
        c = min(all_auto(s))
        cls.setdefault(c, []).append(s)
    out = []
    for i, (c, mem) in enumerate(cls.items()):
        W = words_of(c)
        r = inv(W)
        r['class'] = i; r['n_trans_orbits'] = len(mem); r['n_codes'] = 49*len(mem)
        r['rows'] = list(c); r['words'] = W
        r['negation_overlap'] = sum(1 for x,y in W if ((-x) % 7, (-y) % 7) in set(W))
        dec, ndec = decompose(W, None)
        r['decompose_sizes'] = dec; r['n_decompositions'] = ndec
        print('CLASS', i, 'orbits', len(mem), 'codes', 49*len(mem), {k:v for k,v in r.items() if k not in ('rows','words')})
        # print grid
        g = [['.']*7 for _ in range(7)]
        for x,y in W: g[x][y] = '#'
        for row in g: print('   ', ''.join(row))
        out.append(r)
    json.dump(out, open(OUT, 'w'), indent=1)

if __name__ == '__main__': main()
