#!/usr/bin/env python3
"""Enumerate all 980 optimal C7^2 10-codes by 7-row transfer; additive invariants."""
import json, itertools, collections
import sp_common as C

OUT = C.SIT + '/03_optima980_result.json'

def row_masks():
    out = []
    for m in range(1 << 7):
        # independent on cyclic C7: no two adjacent bits
        ok = True
        for i in range(7):
            if (m >> i) & 1 and (m >> ((i+1) % 7)) & 1: ok = False; break
        if ok: out.append(m)
    return out

def compat(a, b):
    # no column i in a and j in b with cyclic distance <=1
    for i in range(7):
        if (a >> i) & 1:
            for j in range(7):
                if (b >> j) & 1 and min((i-j) % 7, (j-i) % 7) <= 1: return False
    return True

def enumerate_980():
    masks = row_masks()
    print('row masks', len(masks))
    comp = {a: [b for b in masks if compat(a, b)] for a in masks}
    sols = []
    # DFS rows 0..6
    def dfs(rows):
        if len(rows) == 7:
            if compat(rows[-1], rows[0]):
                if sum(bin(x).count('1') for x in rows) == 10:
                    sols.append(tuple(rows))
            return
        if not rows:
            cand = masks
        else:
            cand = comp[rows[-1]]
        for b in cand:
            dfs(rows + [b])
    dfs([])
    return sols

def set_from_rows(rows):
    # rows indexed by first coordinate x, bits by second coordinate y
    w = []
    for x, m in enumerate(rows):
        for y in range(7):
            if (m >> y) & 1: w.append((x, y))
    return w

def inv(w):
    F = F49
    S2 = [F.idx((x, y)) for x, y in w]
    cc = collections.Counter(); cp = collections.Counter()
    for a in S2:
        for b in S2:
            cc[F.add(a, b)] += 1; cp[F.mul(a, b)] += 1
    E = sum(v*v for v in cc.values())
    # translation orbit size
    return len(cc), len(cp), E, sum(v*v for v in cp.values())

F49 = C.Field(2).build()

def main():
    sols = enumerate_980()
    print('num solutions', len(sols))
    assert len(sols) == 980
    # translation orbits (translation in Z7^2 = shift rows/cols)
    def translate(rows, dx, dy):
        out = [0]*7
        for x in range(7):
            m = rows[x]
            nm = 0
            for y in range(7):
                if (m >> y) & 1: nm |= 1 << ((y+dy) % 7)
            out[(x+dx) % 7] = nm
        return tuple(out)
    canon = {}
    for s in sols:
        orbit = [translate(s, dx, dy) for dx in range(7) for dy in range(7)]
        c = min(orbit)
        canon.setdefault(c, 0); canon[c] += 1
    print('translation orbits', len(canon), 'sizes', sorted(set(canon.values())))
    # full automorphism D7 wr S2 orbit on the orbit reps: apply coordinate reflections and swap
    def reflect(rows, axis):
        # axis 0: x -> -x ; axis1: y -> -y
        if axis == 0:
            return tuple(rows[(-x) % 7] for x in range(7))
        else:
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
    reps = list(canon.keys())
    # canonical under D7 wr S2 + translation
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
                        for dy in range(7):
                            res.add(translate(u, dx, dy))
        return res
    canon2 = {}
    for s in reps:
        c = min(all_auto(s)); canon2.setdefault(c, []).append(s)
    print('D7wrS2+translation orbits', len(canon2), 'sizes', sorted(len(v) for v in canon2.values()))
    # invariants of all 980 (sumset etc) and of the 20 translation orbits
    rows_out = []
    for s in sols:
        w = set_from_rows(s)
        ss, ps, E, Ex = inv(w)
        rows_out.append(dict(rows=list(s), sumset=ss, prodset=ps, Eplus=E, Etimes=Ex))
    orbrecs = []
    for c, mult in canon.items():
        w = set_from_rows(c)
        ss, ps, E, Ex = inv(w)
        orbrecs.append(dict(canon=list(c), mult=mult, sumset=ss, prodset=ps, Eplus=E, Etimes=Ex))
    orbrecs.sort(key=lambda r: r['Eplus'])
    for r in orbrecs: print('ORB', r)
    print('sumset distribution', collections.Counter(r['sumset'] for r in rows_out))
    print('Eplus distribution', collections.Counter(r['Eplus'] for r in rows_out))
    json.dump(dict(n=len(sols), n_trans_orbits=len(canon), n_auto_orbits=len(canon2),
                   sumset_dist=dict(collections.Counter(r['sumset'] for r in rows_out)),
                   Eplus_dist=dict(collections.Counter(r['Eplus'] for r in rows_out)),
                   orbrecs=orbrecs), open(OUT, 'w'), indent=1)

if __name__ == '__main__': main()
