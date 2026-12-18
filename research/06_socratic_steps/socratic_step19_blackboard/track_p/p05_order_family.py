r"""'Top-order' family on H_6^m.
Each position j has a linear order >_j on [m]\{j}.  A configuration x = set of disjoint light pairs
(a_i, j_i) (AD letter at a_i, VH letter at j_i, two letter choices per pair) is admissible iff
a_i >_{j_i} j_l for every other pair l (the other VH positions lie below a_i in j_i's order).
Filler: B at c iff c <_{j_i} a_i for all i, else N.  Plus the all-B word.
Letter rule per pair: mode 'VD' -> words (V@j,D@a),(H@j,A@a); mode 'VA' -> (V@j,A@a),(H@j,D@a).
usage: p05_order_family.py m order pmax mode [check]"""
import sys, itertools, math
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from hlib import *

B, A, Vv, Hh, D, N = 0, 1, 2, 3, 4, 5


def make_rank(m, order):
    # rank[j][c] larger = higher in >_j
    R = [[0] * m for _ in range(m)]
    for j in range(m):
        for c in range(m):
            if c == j:
                continue
            d = (c - j) % m
            if order == "near":      # clockwise-near is high
                R[j][c] = m - d
            elif order == "far":
                R[j][c] = d
            elif order == "lin":     # global natural order
                R[j][c] = c
            elif order == "linrev":
                R[j][c] = -c
            elif order == "sym":     # symmetric distance, near high, tie -> clockwise
                dd = min(d, m - d)
                R[j][c] = 2 * (m - dd) + (1 if d <= m - d else 0)
            elif order == "symfar":
                dd = min(d, m - d)
                R[j][c] = 2 * dd + (1 if d <= m - d else 0)
    return R


def configs(m, R, pmax):
    """yield list of pairs (a,j)"""
    def rec(pairs, used, start_j):
        yield list(pairs)
        if len(pairs) == pmax:
            return
        for j in range(m):
            if j in used:
                continue
            # canonical: VH positions increasing
            if pairs and j <= pairs[-1][1]:
                continue
            for a in range(m):
                if a in used or a == j:
                    continue
                newp = pairs + [(a, j)]
                ok = True
                vh = [jj for _, jj in newp]
                for (aa, jj) in newp:
                    for l in vh:
                        if l != jj and not (R[jj][aa] > R[jj][l]):
                            ok = False
                if ok:
                    yield from rec(newp, used | {a, j}, j)
    yield from rec([], set(), -1)


def words_of(m, R, pairs, mode):
    L = set()
    for a, j in pairs:
        L |= {a, j}
    fill = []
    for c in range(m):
        if c in L:
            fill.append(None)
        else:
            fill.append(B if all(R[j][c] < R[j][a] for a, j in pairs) else N)
    if mode == "VD":
        opts = [((Vv, D), (Hh, A))]
    else:
        opts = [((Vv, A), (Hh, D))]
    res = []
    for choice in itertools.product(range(2), repeat=len(pairs)):
        w = list(fill)
        for (a, j), ch in zip(pairs, choice):
            vh, ad = opts[0][ch]
            w[j] = vh; w[a] = ad
        res.append(tuple(w))
    return res


if __name__ == "__main__":
    m = int(sys.argv[1]); order = sys.argv[2]; pmax = int(sys.argv[3]); mode = sys.argv[4]
    check = len(sys.argv) > 5
    R = make_rank(m, order)
    code = []
    for P in configs(m, R, pmax):
        code.extend(words_of(m, R, P, mode))
    assert len(set(code)) == len(code)
    tot = sum(word_w(x) for x in code)
    print(f"m={m} order={order} pmax={pmax} mode={mode} words={len(code)} W={tot} rate={tot**(1/m):.5f}")
    if check:
        bad = 0
        for x, y in itertools.combinations(code, 2):
            if all(CONF[p][q] for p, q in zip(x, y)):
                bad += 1
                if bad <= 5:
                    print("CONFLICT", to_str(x), to_str(y))
        print("conflicts", bad)
