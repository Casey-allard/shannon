"""CNF of the shadow (box-cover) formulation (Lemma S6-0) for  H^{boxtimes n} <= T.
Written separately from shadow_model.py (CP-SAT). Variables: s(t,j,i) = "i in sigma_j(t)", and
y(p,t) = "point p is covered by box(t)" (only the direction y -> s is needed).
Usage: shadow_cnf.py BASE n RIGHTJSON out.cnf [--fixK]  (RIGHTJSON e.g. '[[2,["C5","C5"]],[1,[]]]')
--fixK : optional sound symmetry break (only valid when T has a K1 component): none used by default.
Also writes out.cnf.map (json) to decode s variables.
"""
import json, sys
from itertools import product

GR = {"C5": (5, (1, 4)), "C7": (7, (1, 6)), "C7bar": (7, (2, 3, 4, 5))}

def nbrs(name):
    n, d = GR[name]
    return n, [frozenset((x + e) % n for e in d) for x in range(n)]

def main():
    base, n = sys.argv[1], int(sys.argv[2])
    right = json.loads(sys.argv[3])
    out = sys.argv[4]
    nb, NH = nbrs(base)
    T = []
    for ti, (mult, facs) in enumerate(right):
        for c in range(mult):
            for tup in product(*[range(nbrs(f)[0]) for f in facs]):
                T.append((ti, c, tup, tuple(facs)))
    def close(a, b):
        if (a[0], a[1]) != (b[0], b[1]):
            return False
        for f, x, y in zip(a[3], a[2], b[2]):
            if x != y and y not in nbrs(f)[1][x]:
                return False
        return True
    nT = len(T)
    sv = lambda t, j, i: 1 + (t * n + j) * nb + i
    base_y = nT * n * nb
    pts = list(product(range(nb), repeat=n))
    yv = lambda pi, t: base_y + 1 + pi * nT + t
    cls = []
    # (a) for close pairs (t,u) incl. t==u: no i,k distinct non-adjacent in H both present
    for t in range(nT):
        for u in range(t, nT):
            if not close(T[t], T[u]):
                continue
            for j in range(n):
                for i in range(nb):
                    for k in range(nb):
                        if i == k or k in NH[i]:
                            continue
                        if t == u and k < i:
                            continue
                        cls.append([-sv(t, j, i), -sv(u, j, k)])
    # (b) coverage: OR_t y(p,t); y(p,t) -> s(t,j,p_j)
    for pi, p in enumerate(pts):
        cls.append([yv(pi, t) for t in range(nT)])
        for t in range(nT):
            for j in range(n):
                cls.append([-yv(pi, t), sv(t, j, p[j])])
    nv = base_y + len(pts) * nT
    with open(out, "w") as fh:
        fh.write(f"p cnf {nv} {len(cls)}\n")
        for c in cls:
            fh.write(" ".join(map(str, c)) + " 0\n")
    with open(out + ".map", "w") as fh:
        json.dump({"T": [[a, b, list(c), list(d)] for a, b, c, d in T], "n": n, "nb": nb, "base": base}, fh)
    print(json.dumps({"targets": nT, "vars": nv, "clauses": len(cls)}))

if __name__ == "__main__":
    main()
