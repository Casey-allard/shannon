"""INDEPENDENT verifier for multi-zone pattern codes (no code shared with builders).
Input file: one codeword-family per line, zone patterns separated by '||', e.g.
    B|a|D || D|v|B
Each zone pattern is realised on every support inside its zone; a family = all combinations.
Usage: v_zones.py FILE m1,m2[,...] wB,wA,wV,wH,wD
Builds every explicit word, checks there are no duplicates and no confusable pair
(C5 on B,A,V,H,D; coordinate confusable iff equal or cyclically adjacent), and prints the
exact weighted size.  With zone length m_z >= 2*(max level in zone z) every interleaving
inside a zone is realised, so a clean check certifies the family for all zone lengths.
"""
import sys, itertools
import numpy as np

IDX = {"B": 0, "A": 1, "V": 2, "H": 3, "D": 4}


def zone_words(pat, mz):
    toks = [t.strip() for t in pat.strip().split("|")]
    gaps = [IDX[t] for t in toks[0::2]]
    labs = [IDX[t.upper()] for t in toks[1::2]]
    out = []
    for sup in itertools.combinations(range(mz), len(labs)):
        w, k = [], 0
        for p in range(mz):
            if k < len(sup) and sup[k] == p:
                w.append(labs[k]); k += 1
            else:
                w.append(gaps[k])
        out.append(w)
    return out


def main():
    ms = [int(x) for x in sys.argv[2].split(",")]
    wt = [int(x) for x in sys.argv[3].split(",")]
    words = []
    with open(sys.argv[1]) as fh:
        for line in fh:
            if not line.strip():
                continue
            zs = line.split("||")
            assert len(zs) == len(ms)
            parts = [zone_words(z, mz) for z, mz in zip(zs, ms)]
            for combo in itertools.product(*parts):
                words.append(tuple(c for part in combo for c in part))
    assert len(set(words)) == len(words), "duplicate words"
    W = np.array(words, dtype=np.int8)
    bad = 0
    CH = max(1, 30_000_000 // (len(W) * W.shape[1] + 1))
    for a in range(0, len(W), CH):
        d = (W[a:a + CH, None, :] - W[None, :, :]) % 5
        M = np.all((d == 0) | (d == 1) | (d == 4), axis=2)
        for r in range(M.shape[0]):
            M[r, a + r] = False
        bad += int(M.sum())
    tot = 0
    for x in words:
        p = 1
        for c in x:
            p *= wt[c]
        tot += p
    print(f"words={len(words)} confusable ordered pairs={bad} weighted size={tot}")


if __name__ == "__main__":
    main()
