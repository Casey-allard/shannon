"""Standalone witness checker (shares no code with relgraphs.py / the CNF encoder).

Usage: check_relation.py witness.json
witness.json = {"spec": {"left": [...], "right": [...]}, "witness": [[[ti,c,[tuple]], [ti,c,[tuple]]], ...]}
Checks: (1) the witness is a total function on the left vertex set (every vertex exactly once);
(2) every image is a valid right vertex; (3) every distinct non-adjacent left pair maps to a
distinct non-adjacent right pair (Zuiddam cohomomorphism, G<=H iff hom from complement to complement).
"""
import json, sys
from itertools import product

# independent definitions of the base graphs by explicit edge sets
def cyc_edges(n, steps):
    E = set()
    for i in range(n):
        for s in steps:
            E.add(frozenset((i, (i + s) % n)))
    return E

GRAPHS = {
    "C5": (5, cyc_edges(5, [1])),
    "C7": (7, cyc_edges(7, [1])),
    "C7bar": (7, cyc_edges(7, [2, 3])),
    "K2": (2, {frozenset((0, 1))}),
    "K3": (3, cyc_edges(3, [1])),
}

def strong_adj_or_eq(factors, x, y):
    for f, a, b in zip(factors, x, y):
        if a != b and frozenset((a, b)) not in GRAPHS[f][1]:
            return False
    return True

def main(path):
    with open(path) as fh:
        D = json.load(fh)
    L, R = D["spec"]["left"], D["spec"]["right"]
    # enumerate left vertices independently
    left = set()
    for ti, t in enumerate(L):
        for c in range(t["mult"]):
            for tup in product(*[range(GRAPHS[f][0]) for f in t["factors"]]):
                left.add((ti, c, tuple(tup)))
    f = {}
    for a, b in D["witness"]:
        key = (a[0], a[1], tuple(a[2]))
        assert key in left, ("unknown left vertex", key)
        assert key not in f, ("duplicate", key)
        img = (b[0], b[1], tuple(b[2]))
        ti, c, tup = img
        assert 0 <= ti < len(R) and 0 <= c < R[ti]["mult"], ("bad image comp", img)
        assert len(tup) == len(R[ti]["factors"]), ("bad image arity", img)
        for fac, x in zip(R[ti]["factors"], tup):
            assert 0 <= x < GRAPHS[fac][0], ("bad coord", img)
        f[key] = img
    assert set(f) == left, "witness not total"
    keys = sorted(left)
    bad = 0
    checked = 0
    for i in range(len(keys)):
        u = keys[i]
        for j in range(i + 1, len(keys)):
            v = keys[j]
            # adjacency in left: same term, same copy, strong-adjacent (distinct vertices)
            adjL = (u[0] == v[0] and u[1] == v[1] and strong_adj_or_eq(L[u[0]]["factors"], u[2], v[2]))
            if adjL:
                continue
            checked += 1
            fu, fv = f[u], f[v]
            if fu == fv:
                bad += 1; continue
            if fu[0] == fv[0] and fu[1] == fv[1] and strong_adj_or_eq(R[fu[0]]["factors"], fu[2], fv[2]):
                bad += 1
    print(json.dumps({"file": path, "left_vertices": len(left), "nonadjacent_pairs_checked": checked,
                      "violations": bad, "VALID": bad == 0}))
    return 0 if bad == 0 else 1

if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
