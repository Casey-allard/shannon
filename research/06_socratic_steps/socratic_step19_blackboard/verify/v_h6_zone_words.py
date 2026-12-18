"""Lead's zero-shared-code verifier for multi-zone marked-skeleton codes on H6.

H6 = pentagon B-A-V-H-D (cycle) plus pendant N attached to B.
Weights: B 359, A 19, V 8, H 8, D 26, N 322.

Input file: one zone tuple per line, "S1 || S2 [|| S3 ...]", skeleton "g0|l1|g1|...|lt|gt"
(gaps g in {B,N}, lights l in {A,V,H,D}); a skeleton is realised as every word
g0^a0 l1 g1^a1 ... lt gt^at of the zone length.  Lines starting with '#' are ignored.

Check: expand every tuple to explicit words; require no duplicate words; then for
every pair of distinct code words require some coordinate where the letters are
distinct and non-adjacent.  Done exactly by the count product P = R1 M R2 (2 zones)
where Ri = "equal or adjacent" on the zone-i word list and M = code indicator:
the code is valid iff P[i,j] == 1 for every code word (i,j).
For k > 2 zones the first k-1 zones are flattened into one block first.

Usage: v_h6_zone_words.py FILE m1,m2[,m3...]
"""
import sys
import itertools
import numpy as np

W = {"B": 359, "A": 19, "V": 8, "H": 8, "D": 26, "N": 322}
EDGES = {("B", "A"), ("A", "V"), ("V", "H"), ("H", "D"), ("D", "B"), ("N", "B")}
LET = "BAVHDN"
ADJ = np.zeros((6, 6), dtype=bool)
for x in LET:
    for y in LET:
        ADJ[LET.index(x), LET.index(y)] = (x == y) or ((x, y) in EDGES) or ((y, x) in EDGES)


def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, parts - 1):
            yield (first,) + rest


def realise(skel, m):
    tok = skel.split("|")
    assert len(tok) % 2 == 1, skel
    gaps = tok[0::2]
    lights = tok[1::2]
    assert all(g in ("B", "N") for g in gaps), skel
    assert all(l in ("A", "V", "H", "D") for l in lights), skel
    t = len(lights)
    out = []
    for comp in compositions(m - t, t + 1):
        w = []
        for i in range(t + 1):
            w.append(gaps[i] * comp[i])
            if i < t:
                w.append(lights[i])
        out.append("".join(w))
    assert all(len(x) == m for x in out)
    return out


def rel_matrix(words):
    arr = np.array([[LET.index(c) for c in w] for w in words], dtype=np.int64)
    n, m = arr.shape
    R = np.ones((n, n), dtype=bool)
    for k in range(m):
        col = arr[:, k]
        R &= ADJ[col[:, None], col[None, :]]
    return R


def main():
    path, ms = sys.argv[1], [int(x) for x in sys.argv[2].split(",")]
    tuples = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = [p.strip() for p in line.split("||")]
            assert len(parts) == len(ms), line
            tuples.append(parts)
    # expand
    blocks_a, blocks_b = [], []  # first k-1 zones flattened, last zone
    code = []
    for tp in tuples:
        zs = [realise(s, m) for s, m in zip(tp, ms)]
        for combo in itertools.product(*zs[:-1]):
            a = "".join(combo)
            for b in zs[-1]:
                code.append((a, b))
    nwords = len(code)
    if len(set(code)) != nwords:
        print("FAIL duplicate words", nwords - len(set(code)))
        sys.exit(1)
    weight = 0
    for a, b in code:
        p = 1
        for c in a + b:
            p *= W[c]
        weight += p
    ua = sorted({a for a, _ in code})
    ub = sorted({b for _, b in code})
    ia = {w: i for i, w in enumerate(ua)}
    ib = {w: i for i, w in enumerate(ub)}
    print(f"tuples={len(tuples)} words={nwords} distinct_A={len(ua)} distinct_B={len(ub)}")
    R1 = rel_matrix(ua).astype(np.float64)
    R2 = rel_matrix(ub).astype(np.float64)
    M = np.zeros((len(ua), len(ub)), dtype=np.float64)
    for a, b in code:
        M[ia[a], ib[b]] = 1.0
    P = R1 @ M @ R2
    vals = P[M > 0]
    bad = int(np.sum(vals != 1.0))
    print(f"min_count={vals.min():.0f} max_count={vals.max():.0f} code_words_in_conflict={bad}")
    n = sum(ms)
    rate = float(weight) ** (1.0 / n)
    # high-precision rate
    from decimal import Decimal, getcontext
    getcontext().prec = 40
    rate_hp = Decimal(weight) ** (Decimal(1) / Decimal(n))
    print(f"W={weight}")
    print(f"n={n} rate={rate_hp:.9f}")
    print("PASS" if bad == 0 else "FAIL")
    sys.exit(0 if bad == 0 else 1)


if __name__ == "__main__":
    main()
