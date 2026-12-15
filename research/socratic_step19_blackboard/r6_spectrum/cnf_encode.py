"""Independent CNF encoder for 'left <= right' (Zuiddam cohomomorphism), DIRECT encoding.

Shares no code with relgraphs.py (CP-SAT builder, coordinate encoding) or check_relation.py.
Variables x[u][t] = "left vertex u maps to right vertex t" (u, t enumerated explicitly).
Clauses: (1) each u maps somewhere: OR_t x[u][t];
         (2) for every unordered left pair {u,v} that is distinct and NON-adjacent, and every ordered
             right pair (t, t') with t == t' or t ~ t' (adjacent in right):  -x[u][t] OR -x[v][t'].
(No at-most-one clauses are needed: any satisfying assignment yields a valid map by choosing any true t.)
Usage: cnf_encode.py spec.json out.cnf [--fix0 t_index]
"""
import json, sys
from itertools import product

def make_graph(name):
    # explicit neighbour sets via modular differences, written independently
    if name == "C5":
        n, diffs = 5, (1, 4)
    elif name == "C7":
        n, diffs = 7, (1, 6)
    elif name == "C7bar":
        n, diffs = 7, (2, 3, 4, 5)
    elif name == "K2":
        n, diffs = 2, (1,)
    elif name == "K3":
        n, diffs = 3, (1, 2)
    else:
        raise ValueError(name)
    return n, [set((i + d) % n for d in diffs) for i in range(n)]

def expand(side):
    verts = []
    for ti, term in enumerate(side):
        gs = [make_graph(f) for f in term["factors"]]
        for c in range(term["mult"]):
            for tup in product(*[range(g[0]) for g in gs]):
                verts.append((ti, c, tup))
    nb = {ti: [make_graph(f)[1] for f in term["factors"]] for ti, term in enumerate(side)}
    return verts, nb

def close(nb, a, b):
    """True iff a == b or a ~ b (distinct adjacent) in the disjoint union of strong products."""
    if a[0] != b[0] or a[1] != b[1]:
        return False
    for N, x, y in zip(nb[a[0]], a[2], b[2]):
        if x != y and y not in N[x]:
            return False
    return True

def main():
    with open(sys.argv[1]) as fh:
        spec = json.load(fh)
    out = sys.argv[2]
    fix0 = None
    if "--fix0" in sys.argv:
        fix0 = [int(s) for s in sys.argv[sys.argv.index("--fix0") + 1].split(",")]
    LV, Lnb = expand(spec["left"])
    RV, Rnb = expand(spec["right"])
    nL, nR = len(LV), len(RV)
    var = lambda u, t: u * nR + t + 1
    closeR = [[t2 for t2 in range(nR) if close(Rnb, RV[t1], RV[t2])] for t1 in range(nR)]
    clauses = []
    for u in range(nL):
        clauses.append([var(u, t) for t in range(nR)])
    npairs = 0
    for u in range(nL):
        for v in range(u + 1, nL):
            if close(Lnb, LV[u], LV[v]):
                continue  # adjacent (u != v), no constraint
            npairs += 1
            for t in range(nR):
                for t2 in closeR[t]:
                    clauses.append([-var(u, t), -var(v, t2)])
    if fix0 is not None:
        # sound symmetry break supplied by caller: left vertex 0 maps into the given set of right vertices
        clauses.append([var(0, t) for t in fix0])
    with open(out, "w") as fh:
        fh.write(f"p cnf {nL * nR} {len(clauses)}\n")
        for c in clauses:
            fh.write(" ".join(map(str, c)) + " 0\n")
    print(json.dumps({"nL": nL, "nR": nR, "vars": nL * nR, "clauses": len(clauses), "nonadj_pairs": npairs}))

if __name__ == "__main__":
    main()
