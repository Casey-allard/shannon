"""Seat T: product-structure verifier for k-zone skeleton/pattern codes ("z1 || z2 || ..." per line).
Per zone: explicit realisation words of each skeleton (own expander), self-feasibility by explicit word pairs,
zone relation R_z[p,q] = some realisation of p confusable with some realisation of q (incl. equal words).
Product lemma [PROVED]: two tuples are confusable as word sets iff R_z holds in every zone; distinct words of one
tuple are separated iff every zone skeleton is self-feasible.  Weight = sum over tuples of prod of exact zone weights.
usage: t_verify_zones.py BASE codefile m1,m2,... [expected_weight]
"""
import sys, itertools
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from t_verify_words import base
from t_expand_zones import realise


def main():
    bname, fn, ms = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3].split(",")]
    exp = int(sys.argv[4]) if len(sys.argv) > 4 else None
    let, w, N = base(bname)
    tuples = []
    with open(fn) as fh:
        for line in fh:
            line = line.strip()
            if line and not line.startswith("#"):
                tuples.append(tuple(z.strip() for z in line.split("||")))
    k = len(ms)
    assert all(len(t) == k for t in tuples)
    assert len(set(tuples)) == len(tuples), "repeated tuple"
    idx, R, W = [], [], []
    for z in range(k):
        sk = sorted({t[z] for t in tuples})
        pos = {s: i for i, s in enumerate(sk)}
        sets = [realise(s, ms[z]) for s in sk]
        assert all(sets), "empty realisation set"
        allw = sorted({x for S in sets for x in S}); wi = {x: i for i, x in enumerate(allw)}
        X = np.array([[let.index(c) for c in x] for x in allw], dtype=np.int8)
        Cw = np.ones((len(allw), len(allw)), bool)
        for t in range(ms[z]):
            Cw &= N[X[:, t][:, None], X[:, t][None, :]]
        for S in sets:                                   # self-feasibility
            ii = [wi[x] for x in S]
            sub = Cw[np.ix_(ii, ii)].copy(); np.fill_diagonal(sub, False)
            assert len(set(S)) == len(S) and not sub.any(), "zone skeleton not self-feasible"
        Inc = np.zeros((len(sk), len(allw)), np.float32)
        for i, S in enumerate(sets):
            Inc[i, [wi[x] for x in S]] = 1
        Rz = (Inc @ Cw.astype(np.float32) @ Inc.T) > 0
        wz = []
        for S in sets:
            tot = 0
            for x in S:
                p = 1
                for c in x:
                    p *= w[let.index(c)]
                tot += p
            wz.append(tot)
        idx.append(np.array([pos[t[z]] for t in tuples])); R.append(Rz); W.append(wz)
        print(f"zone {z}: {len(sk)} skeletons, relation density {Rz.mean():.3f}", flush=True)
    n = len(tuples)
    bad = 0
    I = np.stack(idx, 1)
    for i in range(n):
        M = np.ones(n, bool)
        for z in range(k):
            M &= R[z][I[i, z], I[:, z]]
        M[i] = False
        bad += int(M.sum())
    bad //= 2
    tot = sum(int(np.prod([W[z][I[i, z]] for z in range(k)], dtype=object)) for i in range(n))
    m = sum(ms)
    nwords = sum(int(np.prod([len(realise(tuples[i][z], ms[z])) for z in range(k)])) for i in range(n))
    print(f"base={bname} file={fn} zones={ms} tuples={n} words={nwords} weight={tot} rate={tot ** (1.0/m):.9f} "
          f"confusable_tuple_pairs={bad}")
    if exp is not None:
        print("weight matches expected" if exp == tot else f"WEIGHT MISMATCH expected {exp}")


if __name__ == "__main__":
    main()
