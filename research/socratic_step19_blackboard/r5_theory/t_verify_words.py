"""Seat T (round 5) zero-shared-code word-list verifier.

usage: t_verify_words.py BASE wordfile [expected_weight] [m]
  BASE: Pstar | H6 | PK:<K>  (P_K = C5[K,1,1,1,K], order B,A,V,H,D)
  wordfile: one word per line (first whitespace token; letters from the base alphabet);
            any further tokens are ignored.  Lines starting with '#' are skipped.
Checks: all words same length, all distinct, exact integer weight (python int), and
0 confusable pairs, where x~y iff for every coordinate x_t == y_t or {x_t,y_t} is an edge.
Pairwise check by bitsets: for each word i, AND over t of bitset{ j : X[j,t] in N[X[i,t]] }.
Shares no code with any builder or other verifier.
"""
import sys
import numpy as np


def base(name):
    if name == "Pstar":
        let, w = "BAVHD", [359, 19, 8, 8, 348]
        E = ["BA", "AV", "VH", "HD", "DB"]
    elif name == "H6":
        let, w = "BAVHDN", [359, 19, 8, 8, 26, 322]
        E = ["BA", "AV", "VH", "HD", "DB", "BN"]
    elif name.startswith("PK:"):
        K = int(name[3:])
        let, w = "BAVHD", [K, 1, 1, 1, K]
        E = ["BA", "AV", "VH", "HD", "DB"]
    else:
        raise SystemExit("unknown base")
    k = len(let)
    N = np.eye(k, dtype=bool)
    for e in E:
        a, b = let.index(e[0]), let.index(e[1])
        N[a, b] = N[b, a] = True
    return let, w, N


def main():
    bname, fn = sys.argv[1], sys.argv[2]
    exp = int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3] != "-" else None
    let, w, N = base(bname)
    words = []
    with open(fn) as fh:
        lines = fh.read().splitlines()
    for line in lines:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        words.append(line.split()[0])
    m = len(words[0])
    assert all(len(x) == m for x in words), "ragged lengths"
    assert len(set(words)) == len(words), "duplicate words"
    X = np.array([[let.index(c) for c in x] for x in words], dtype=np.int8)
    n = len(words)
    W = 0
    for row in X:
        p = 1
        for c in row:
            p *= w[int(c)]
        W += p
    # bitsets
    nb = (n + 63) // 64
    k = len(let)
    bits = np.zeros((m, k, nb), dtype=np.uint64)
    for t in range(m):
        col = X[:, t]
        for s in range(k):
            mask = N[s][col]                         # j with X[j,t] in N[s]
            pad = np.zeros(nb * 64, bool); pad[:n] = mask
            bits[t, s] = np.frombuffer(np.packbits(pad, bitorder="little").tobytes(), dtype=np.uint64)
    bad = 0
    examples = []
    for i in range(n):
        acc = bits[0, X[i, 0]].copy()
        for t in range(1, m):
            acc &= bits[t, X[i, t]]
            if not acc.any():
                break
        # remove self
        acc[i // 64] &= ~np.uint64(1 << (i % 64))
        c = int(sum(bin(int(v)).count("1") for v in acc if v))
        if c:
            bad += c
            if len(examples) < 5:
                js = [j for j in range(n) if (int(acc[j // 64]) >> (j % 64)) & 1]
                examples.append((words[i], words[js[0]]))
    bad //= 2
    rate = W ** (1.0 / m)
    print(f"base={bname} file={fn} m={m} words={n} weight={W} rate={rate:.9f} confusable_pairs={bad}")
    if examples:
        print("examples:", examples)
    if exp is not None:
        print("weight matches expected" if exp == W else f"WEIGHT MISMATCH expected {exp}")
    return 0 if bad == 0 and (exp is None or exp == W) else 1


if __name__ == "__main__":
    sys.exit(main())
