"""Work in the shared sheared waveguide box W_555 containing the official and
func 367 witnesses.  A has rows A1,A2,A3 (support-5 linear forms) plus two
completion rows; y = A x mod 7.  Analyze occupancy of the 5x5x5 box slices."""
import json, os, itertools
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
FUNC = os.path.abspath(os.path.join(CAMPAIGN, "..", "..", "02_discovery_stages", "stage22", "cycle1", "witness_func_c7_pow5_367v.json"))


def load(path):
    if path.endswith(".json"):
        with open(path) as f:
            return [tuple(x) for x in json.load(f)["vertices"]]
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith("#"):
                pts.append(tuple(int(t) for t in s.split()))
    return pts


def matvec(A, x):
    return tuple(sum(A[i][j] * x[j] for j in range(5)) % 7 for i in range(5))


def main():
    S = load(os.path.join(CAMPAIGN, "seeds", "d5_M367.txt"))
    F = load(FUNC)
    A1 = (1, 1, 0, 1, 4)
    A2 = (1, 2, 2, 0, 5)
    A3 = (1, 3, 6, 6, 0)
    # find two completion rows; try standard basis vectors, compute determinant
    def det(M):
        M = [list(map(lambda x: x % 7, row)) for row in M]
        n = len(M)
        d = 1
        for i in range(n):
            piv = next((r for r in range(i, n) if M[r][i] % 7), None)
            if piv is None:
                return 0
            if piv != i:
                M[i], M[piv] = M[piv], M[i]
                d = -d
            d = d * M[i][i] % 7
            inv = pow(M[i][i], -1, 7)
            for r in range(i + 1, n):
                fac = M[r][i] * inv % 7
                for c in range(i, n):
                    M[r][c] = (M[r][c] - fac * M[i][c]) % 7
        return d % 7
    comp = None
    for u in range(5):
        for v in range(u + 1, 5):
            M = [list(A1), list(A2), list(A3)]
            e1 = [0] * 5; e1[u] = 1
            e2 = [0] * 5; e2[v] = 1
            M += [e1, e2]
            if det(M) != 0:
                comp = (e1, e2)
                break
        if comp:
            break
    A = [list(A1), list(A2), list(A3), list(comp[0]), list(comp[1])]
    print("A:", A, "det:", det(A))
    for tag, pts in [("official", S), ("func", F)]:
        ys = [matvec(A, p) for p in pts]
        for j in range(3):
            h = Counter(y[j] for y in ys)
            print(tag, "y[%d]" % j, sorted(h.items()))
        h = Counter(y[3:] for y in ys)
        print(tag, "y[3:] distinct", len(h), "max", max(h.values()))
        # joint occupancy y0,y1,y2
        cell = Counter(y[:3] for y in ys)
        print(tag, "cells distinct", len(cell), "of 125; size hist",
              sorted(Counter(cell.values()).items()))
        # print 5x5 tables by summing over y2
        for a in range(3):
            for b in range(a + 1, 3):
                tab = Counter((y[a], y[b]) for y in ys)
                print(tag, f"pair y{a},y{b} table (5x5):")
                vals_a = sorted({k[0] for k in tab})
                vals_b = sorted({k[1] for k in tab})
                # note values are arbitrary subsets of 0..6; print raw grid
                for va in range(7):
                    row = [tab.get((va, vb), 0) for vb in range(7)]
                    if sum(row):
                        print("   ", va, row)
        # layer sizes along each y coordinate full 0..6
        for j in range(5):
            print(tag, "layer", j, [sum(1 for y in ys if y[j] == v) for v in range(7)])
    with open(os.path.join(HERE, "box_A.json"), "w") as f:
        json.dump({"A": A, "note": "y = A x mod 7; first three rows are support-5 forms"}, f, indent=1)


if __name__ == "__main__":
    main()
