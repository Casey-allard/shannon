"""Order-invariant pattern codes for the weighted pentagon C5[wB,wA,wV,wH,wD] (cyclic B,A,V,H,D).

Letters: B=0 A=1 V=2 H=3 D=4. Coordinates confusable iff equal or adjacent mod 5.
Pattern P of level l: labels lam in {A,V,H}^l, gaps g in {B,D}^(l+1).
Realisation on a support t_1<...<t_l of [m]: lam_i at t_i, g_j on the j-th gap.
A pattern SET is a valid code for every m iff no two realisations (any interleaving of
supports, ties allowed) are confusable unless identical.  This module enumerates patterns,
computes the pairwise/self conflict relation over all interleavings, and saves it.
"""
import itertools, functools, sys, pickle
import numpy as np

CONF = np.zeros((5, 5), bool)
for a in range(5):
    for b in range(5):
        CONF[a, b] = (a - b) % 5 in (0, 1, 4)
LIGHT = (1, 2, 3)
HEAVY = (0, 4)


MAXSTRONG = 99


def patterns(l):
    out = []
    for lam in itertools.product(LIGHT, repeat=l):
        if sum(1 for x in lam if x != 2) > MAXSTRONG:
            continue
        for g in itertools.product(HEAVY, repeat=l + 1):
            out.append(lam + g)          # feature vector: labels then gaps
    return np.array(out, dtype=np.int8).reshape(len(out), 2 * l + 1)


@functools.lru_cache(None)
def arrangements(l1, l2):
    """All merges of l1 P-points and l2 Q-points with ties.  Each arrangement is a list of
    events (fp, fq): feature index into P's and Q's feature vectors."""
    res = []

    def rec(i, j, ev):
        if i == l1 and j == l2:
            res.append(tuple(ev))
            return
        # P-only point i (Q in gap j)
        if i < l1:
            rec(i + 1, j, ev + [(i, l2 + j)])
        if j < l2:
            rec(i, j + 1, ev + [(l1 + i, j)])
        if i < l1 and j < l2:
            rec(i + 1, j + 1, ev + [(i, j)])
    rec(0, 0, [])
    # feature index convention: P features 0..l1-1 labels, l1..2l1 gaps; same for Q.
    fixed = []
    for ev in res:
        evs = []
        for a, b in ev:
            evs.append((a, b))
        fixed.append(evs)
    return fixed


def _fix(l1, l2, arr):
    # convert (P-only i, gap j) encodings: above rec used (i, l2+j) for P label i vs Q gap j
    # and (l1+i, j) for P gap i vs Q label j; (i, j) both labels.
    return arr


def conflict_matrix(P1, l1, P2, l2, same=False):
    """bool matrix C[a,b] = some interleaving makes realisations of P1[a], P2[b] confusable
    (excluding the identical realisation when same and a==b)."""
    n1, n2 = len(P1), len(P2)
    C = np.zeros((n1, n2), bool)
    for ev in arrangements(l1, l2):
        M = np.ones((n1, n2), bool)
        alltie = True
        for a, b in ev:
            # decode
            if a < l1 and b < l2 and not (b >= l2):
                pass
            M &= CONF[P1[:, a][:, None], P2[:, b][None, :]]
        # identical realisation: all events ties and same pattern
        if same and l1 == l2 and all(a < l1 and b < l2 for a, b in ev):
            np.fill_diagonal(M, False)
        C |= M
    return C


def main(Lmax, outfile):
    P = {l: patterns(l) for l in range(Lmax + 1)}
    # self-feasibility
    keep = {}
    for l in range(Lmax + 1):
        ok = np.ones(len(P[l]), bool)
        for ev in arrangements(l, l):
            if all(a < l and b < l for a, b in ev):
                continue
            M = np.ones(len(P[l]), bool)
            for a, b in ev:
                M &= CONF[P[l][:, a], P[l][:, b]]
            ok &= ~M
        keep[l] = np.nonzero(ok)[0]
        print(f"level {l}: {len(P[l])} patterns, self-feasible {ok.sum()}", flush=True)
    Q = {l: P[l][keep[l]] for l in keep}
    confl = {}
    for l1 in range(Lmax + 1):
        for l2 in range(l1, Lmax + 1):
            C = conflict_matrix(Q[l1], l1, Q[l2], l2, same=(l1 == l2))
            if l1 == l2:
                C = np.triu(C, 1)
            confl[(l1, l2)] = np.argwhere(C)
            print(f"conflicts ({l1},{l2}): {len(confl[(l1, l2)])}", flush=True)
    with open(outfile, "wb") as f:
        pickle.dump({"Q": Q, "confl": confl, "Lmax": Lmax}, f)


if __name__ == "__main__":
    if len(sys.argv) > 3:
        MAXSTRONG = int(sys.argv[3])
    main(int(sys.argv[1]), sys.argv[2])
