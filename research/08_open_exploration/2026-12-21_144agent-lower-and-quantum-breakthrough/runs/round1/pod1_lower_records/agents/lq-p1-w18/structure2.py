"""Deeper slice analysis: are d=8 slices translates of common 5D codes?"""
import os
import collections
import numpy as np
import z7lib

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    seed = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d8_M12143.txt"))
    pts = z7lib.load_points_txt(seed)
    P = np.array(pts, dtype=np.int64)
    keys3 = P[:, 0] * 49 + P[:, 1] * 7 + P[:, 2]
    u, c = np.unique(keys3, return_counts=True)
    h = collections.Counter(c.tolist())
    print("triple size histogram:", dict(sorted(h.items())))
    print("total triples:", len(u), "sum:", int(c.sum()))
    big = [(int(k), int(v)) for k, v in zip(u, c)]
    big.sort(key=lambda t: -t[1])
    print("top triples:", big[:40])
    # For each big slice canonicalize suffix 5-tuples under independent cyclic translation per coord
    # Use lexicographic-min translation: for each coord choose shift so sorted tuple minimal? expensive.
    # Simpler: check a few slices are translates of each other via comparing sorted-by-coord sequences.
    def slice_of(key):
        m = keys3 == key
        return P[m][:, 3:]  # first 3 = (x0,x1,x2); suffix is x3..x7 (5 coords)

    def canon_translate(S):
        # S: (n,5); canonicalize by translating each coord so min coordinate value=0? not invariant under cyclic
        # take the lexicographically minimum over all 7^5 translations is too much.
        # Instead use translation-invariant signature: sorted pairwise difference counts per coord? use first difference multiset.
        # signature: for each coord, sorted list of pairwise cyclic differences? expensive n^2.
        # use distribution of coord values mod 7 (invariant): counts per value sorted? translation permutes, so sorted counts not invariant enough.
        return None

    # check simple: for each big triple check if suffix = shift of the d=5 seed record set
    s5 = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d5_M367.txt"))
    p5 = np.array(z7lib.load_points_txt(s5), dtype=np.int64)
    print("d5 seed size:", len(p5))
    # test translations of d5 seed (up to 7^5=16807 shifts) against slice via difference set matching:
    # For a slice S, check if exists shift t with S = p5 + t. Use difference from a chosen point: S - p5[0] should equal p5 - p5[0] + t' etc.
    # do it cheaply with sorted flat coordinate signature: hist of differences relative to coordinate-wise mode? skip.
    # Instead check affine structure: pairwise difference multiset per coordinate.

    # examine whether slices equal each other directly
    slices = {}
    for k, v in big:
        slices[k] = slice_of(k)
    # exact equality of suffix sets among slices of same size
    sigs = {}
    for k, S in slices.items():
        Sset = set(map(tuple, S.tolist()))
        sig = tuple(sorted(Sset))
        sigs.setdefault(sig, []).append(k)
    multi = [v for v in sigs.values() if len(v) > 1]
    print("number of identical suffix-sets groups:", len(multi), "sizes:", [len(x) for x in multi][:20])
    # with translations: translate all slices by minus their lexicographically first point, see if equal
    groups = {}
    for k, S in slices.items():
        S = S[np.lexsort(S.T[::-1])]
        t = S[0].copy()
        S2 = (S - t) % 7
        key = tuple(sorted(map(tuple, S2.tolist())))
        groups.setdefault(key, []).append(k)
    print("translation-normalized groups:", len(groups), "sizes:", sorted([len(v) for v in groups.values()], reverse=True)[:20])
    # print pair-coordinate relationships for x0,x1: maybe x0 and x1 form something
    # examine distribution of slice sizes by (x0,x1)
    print("sample slice sizes:")
    for k, v in big[:10]:
        print(k, v, "triple coords", divmod(k // 7, 7), divmod(k, 7))


if __name__ == "__main__":
    main()
