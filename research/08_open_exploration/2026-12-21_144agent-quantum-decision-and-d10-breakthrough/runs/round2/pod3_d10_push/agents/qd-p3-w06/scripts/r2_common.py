"""Shared exact helpers for round-2 fibre analysis (Python-int bitmasks)."""
import collections
OFF5 = [(a,b,c,d,e) for a in (-1,0,1) for b in (-1,0,1) for c in (-1,0,1) for d in (-1,0,1) for e in (-1,0,1)]
ALL = (1 << 16807) - 1

def enc(y):
    r = 0
    for v in y: r = r*7 + v
    return r

def dec(i):
    out = [0]*5
    for k in range(4,-1,-1):
        out[k] = i % 7; i //= 7
    return tuple(out)

def add_off(c, off):
    return ((c[0]+off[0]) % 7, (c[1]+off[1]) % 7, (c[2]+off[2]) % 7, (c[3]+off[3]) % 7, (c[4]+off[4]) % 7)

def closure_mask(F):
    m = 0
    for y in F:
        for off in OFF5:
            m |= 1 << enc(add_off(y, off))
    return m

def build_struct(pts):
    fibers = collections.defaultdict(set)
    for x in pts: fibers[x[:5]].add(x[5:])
    occ = sorted(fibers); occ_set = set(occ)
    fkey = {}; classes = []
    for c in occ:
        fs = frozenset(fibers[c])
        if fs not in fkey:
            fkey[fs] = len(classes); classes.append(sorted(fs))
    cls = {c: fkey[frozenset(fibers[c])] for c in occ}
    sizes = [len(F) for F in classes]
    adj = {}
    for c in occ:
        a = []
        for off in OFF5:
            if off == (0,0,0,0,0): continue
            cp = add_off(c, off)
            if cp in occ_set: a.append(cp)
        adj[c] = sorted(set(a))
    cl = [closure_mask(F) for F in classes]
    allowed = {}
    groups = collections.defaultdict(list)
    for c in occ:
        b = 0
        for x in adj[c]: b |= cl[cls[x]]
        al = ALL & ~b
        allowed[c] = al
        groups[al].append(c)
    return {"fibers": fibers, "occ": occ, "classes": classes, "cls": cls, "sizes": sizes,
            "adj": adj, "closures": cl, "allowed": allowed, "groups": groups}
