"""Independent exact max-weight-independent-set solver (bitset branch & bound, pure Python)
plus helpers for strong products with the pentagon Q and pendant graph H.
Shares no code with port_capacity/*.  Letters: B=0 A=1 V=2 H=3 D=4 N=5 (pentagon B-A-V-H-D-B, N~B)."""
import sys
sys.setrecursionlimit(10000)

def mwis(nv, w, nbr):
    """nbr[i] = bitmask of neighbours of i (no self loops). returns (value, bitmask)."""
    order = sorted(range(nv), key=lambda i: -w[i])
    best = [0, 0]
    # greedy-colouring style bound: sum of max weights over a clique cover is valid but costly;
    # use simple bound = sum of weights of remaining candidates (fine for small instances) refined by
    # a greedy clique partition bound.
    def bound(cand):
        # greedy clique partition: each clique contributes its max weight
        tot = 0
        c = cand
        while c:
            i = (c & -c).bit_length() - 1
            # build clique greedily starting at heaviest? use i
            clique_max = w[i]
            members = 1 << i
            rest = c & ~(1 << i)
            common = nbr[i] & rest
            while common:
                j = (common & -common).bit_length() - 1
                members |= 1 << j
                if w[j] > clique_max: clique_max = w[j]
                common &= nbr[j]
                common &= ~(1 << j)
            tot += clique_max
            c &= ~members
        return tot
    def rec(cand, val, sel):
        if val > best[0]:
            best[0] = val; best[1] = sel
        if not cand: return
        if val + bound(cand) <= best[0]: return
        # branch on heaviest candidate
        i = max((k for k in bits(cand)), key=lambda k: w[k])
        rec(cand & ~nbr[i] & ~(1 << i), val + w[i], sel | (1 << i))
        rec(cand & ~(1 << i), val, sel)
    rec((1 << nv) - 1, 0, 0)
    return best[0], best[1]

def bits(x):
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b

QADJ = {(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)}
HADJ = QADJ | {(0, 5)}
def ladj(E, a, b):
    return a != b and ((a, b) in E or (b, a) in E)

def strong(G_nbr_sets, Gw, L, Lw, E):
    """G given as list of neighbour sets; L letters list; returns (nv, w, nbr, verts)."""
    verts = [(g, l) for g in range(len(Gw)) for l in L]
    idx = {v: k for k, v in enumerate(verts)}
    w = [Gw[g] * Lw[l] for g, l in verts]
    nbr = [0] * len(verts)
    for k, (g, l) in enumerate(verts):
        m = 0
        for k2, (g2, l2) in enumerate(verts):
            if k2 == k: continue
            if (g == g2 or g2 in G_nbr_sets[g]) and (l == l2 or ladj(E, l, l2)):
                m |= 1 << k2
        nbr[k] = m
    return len(verts), w, nbr, verts

def alpha_G(Gn, Gw):
    nv = len(Gw); nbr = [sum(1 << j for j in Gn[i]) for i in range(nv)]
    return mwis(nv, Gw, nbr)

def osl_check(Gn, Gw, q, n):
    aG, _ = alpha_G(Gn, Gw)
    nv, w, nbr, V = strong(Gn, Gw, range(5), q, QADJ)
    aQ, sQ = mwis(nv, w, nbr)
    wH = list(q) + [n]; wH[0] = q[0] + n
    nv, w, nbr, V2 = strong(Gn, Gw, range(6), wH, HADJ)
    aH, sH = mwis(nv, w, nbr)
    return aH, aQ + n * aG, aQ, aG, sQ, V

def is_indep(sel_list, Gn, E):
    for i, (g, l) in enumerate(sel_list):
        for (g2, l2) in sel_list[i + 1:]:
            if (g == g2 or g2 in Gn[g]) and (l == l2 or ladj(E, l, l2)):
                return False
    return True

if __name__ == "__main__":
    C5 = [{1, 4}, {0, 2}, {1, 3}, {2, 4}, {3, 0}]
    for Gw, q, n in [([2, 3, 4, 3, 1], [2, 3, 4, 4, 3], 1),          # known counterexample (non-B-dominant)
                     ([100, 99, 90, 90, 99], [10, 9, 9, 9, 9], 1),     # candidate B-dominant counterexample
                     ([100, 99, 90, 90, 99], [10, 9, 9, 9, 9], 1000)]:
        aH, rhs, aQ, aG, sQ, V = osl_check(C5, Gw, q, n)
        print("Gw", Gw, "q", q, "n", n, " alpha(GxH)=", aH, " alpha(GxQ)+n alpha(G)=", rhs,
              " deficit", rhs - aH, " alpha(GxQ)=", aQ, "alpha(G)=", aG)
        print("   an optimal core code:", [V[k] for k in bits(sQ)])
