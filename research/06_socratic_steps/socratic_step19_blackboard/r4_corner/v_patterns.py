"""INDEPENDENT verifier (shares no code with c1..c4).

Input: text file, one pattern per line written like  D|v|B|a|D  (upper = gap letter,
lower = light label; level = number of lower-case letters).
Checks, by EXPLICIT words:
 (1) for every ordered pair of patterns (P,Q) (including P=Q) and every pair of supports
     S1,S2 in [n], n = |P|+|Q| (this realises every interleaving with ties), the two words
     are non-confusable unless (P,S1) == (Q,S2).  Letter graph: C5 on B,A,V,H,D in cyclic
     order; coordinate confusable iff equal or cyclically adjacent.
 (2) optionally an explicit code for given m: all realisations, full pairwise check, and
     the exact weighted size with letter weights wB,wA,wV,wH,wD (Python integers).
"""
import sys, itertools
import numpy as np

ORDER = {"B": 0, "A": 1, "V": 2, "H": 3, "D": 4}


def parse(s):
    toks = s.strip().split("|")
    gaps = [ORDER[t] for t in toks[0::2]]
    labs = [ORDER[t.upper()] for t in toks[1::2]]
    assert all(t.isupper() for t in toks[0::2]) and all(t.islower() for t in toks[1::2])
    assert all(g in (0, 4) for g in gaps) and all(l in (1, 2, 3) for l in labs)
    assert len(gaps) == len(labs) + 1
    return tuple(labs), tuple(gaps)


def realise(pat, support, n):
    labs, gaps = pat
    w = []
    k = 0
    for pos in range(n):
        if k < len(support) and support[k] == pos:
            w.append(labs[k]); k += 1
        else:
            w.append(gaps[k])
    return w


def all_realisations(pat, n):
    l = len(pat[0])
    sups = list(itertools.combinations(range(n), l))
    return sups, np.array([realise(pat, s, n) for s in sups], dtype=np.int8).reshape(len(sups), n)


def confusable_matrix(W1, W2):
    d = (W1[:, None, :] - W2[None, :, :]) % 5
    return np.all((d == 0) | (d == 1) | (d == 4), axis=2)


def check_pair(P, Q, same):
    n = len(P[0]) + len(Q[0])
    if n == 0:
        raise ValueError("level-0 pairs handled in main")
    s1, W1 = all_realisations(P, n)
    s2, W2 = all_realisations(Q, n)
    M = confusable_matrix(W1, W2)
    if same:
        for i in range(len(s1)):
            M[i, i] = False  # identical (pattern, support)
    return not M.any()


def main():
    with open(sys.argv[1]) as fh:
        pats = [parse(line) for line in fh if line.strip()]
    bad = 0
    for i in range(len(pats)):
        for j in range(i, len(pats)):
            if i == j:
                ok = check_pair(pats[i], pats[i], True) if len(pats[i][0]) > 0 else True
            else:
                ok = check_pair(pats[i], pats[j], False) if len(pats[i][0]) + len(pats[j][0]) > 0 else False
            if not ok:
                bad += 1
                print("CONFLICT", i, j)
    print(f"patterns={len(pats)} pair checks done, conflicts={bad}")
    if len(sys.argv) > 2:
        m = int(sys.argv[2])
        w = [int(x) for x in sys.argv[3].split(",")]
        words = []
        for P in pats:
            for s in itertools.combinations(range(m), len(P[0])):
                words.append(tuple(realise(P, s, m)))
        assert len(set(words)) == len(words), "duplicate words"
        W = np.array(words, dtype=np.int8)
        conf = 0
        for a in range(0, len(W), 2000):
            M = confusable_matrix(W[a:a + 2000], W)
            for r in range(M.shape[0]):
                M[r, a + r] = False
            conf += int(M.sum())
        tot = 0
        for x in words:
            p = 1
            for c in x:
                p *= w[c]
            tot += p
        print(f"explicit m={m}: words={len(words)} confusable ordered pairs={conf} weighted size={tot}")


if __name__ == "__main__":
    main()
