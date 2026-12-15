"""Lead zero-shared-code verifier for CORNER-track multi-zone family codes.

Written from the file-format description only (no code copied from r4_corner/).
File: one family per line; zones separated by '||'; inside a zone, tokens separated by '|'
alternate background letter (even positions) and light label (odd positions):
    G0|l1|G1|l2|G2  -> on every choice of positions s1<s2 in the zone, put l1 at s1, l2 at s2,
                       G0 before s1, G1 between, G2 after.
Letters B,A,V,H,D form the 5-cycle B-A-V-H-D-B.  Two distinct words clash iff in every
coordinate the letters are equal or adjacent on that cycle.

Usage: v_families.py FILE m1,m2,... wB,wA,wV,wH,wD
Checks: no duplicate words, no clashing pair (bitset intersection over coordinates),
prints exact integer weight and its m-th root.
"""
import sys
from decimal import Decimal, getcontext

import numpy as np

CYC = ["B", "A", "V", "H", "D"]
POS = {c: i for i, c in enumerate(CYC)}
CLOSED = {}
for i, c in enumerate(CYC):
    CLOSED[i] = {i, (i + 1) % 5, (i - 1) % 5}


def expand_zone(pattern, length):
    toks = [t.strip() for t in pattern.split("|")]
    if len(toks) % 2 != 1:
        raise ValueError("bad zone pattern: " + pattern)
    bg = [POS[t.upper()] for t in toks[0::2]]
    lab = [POS[t.upper()] for t in toks[1::2]]
    k = len(lab)
    res = []

    def rec(pos, j, cur):
        # j labels placed so far; cur is the word built up to position pos
        if pos == length:
            if j == k:
                res.append(tuple(cur))
            return
        remaining = length - pos
        if k - j > remaining:
            return
        if j < k:
            cur.append(lab[j])
            rec(pos + 1, j + 1, cur)
            cur.pop()
        if k - j < remaining:
            cur.append(bg[j])
            rec(pos + 1, j, cur)
            cur.pop()

    rec(0, 0, [])
    return res


def main():
    path, ms_s, ws_s = sys.argv[1], sys.argv[2], sys.argv[3]
    ms = [int(x) for x in ms_s.split(",")]
    wt = [int(x) for x in ws_s.split(",")]
    m = sum(ms)
    words = []
    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            zones = line.rstrip("\n").split("||")
            if len(zones) != len(ms):
                raise ValueError("zone count mismatch: " + line)
            fam = [()]
            for z, L in zip(zones, ms):
                part = expand_zone(z, L)
                fam = [a + b for a in fam for b in part]
            words.extend(fam)
    n = len(words)
    if len(set(words)) != n:
        print(f"DUPLICATES: {n - len(set(words))}")
        sys.exit(1)
    W = np.array(words, dtype=np.int8)
    assert W.shape == (n, m)
    # masks[p][c] = packed bitset of words whose letter at p is in CLOSED[c]
    masks = []
    for p in range(m):
        col = W[:, p]
        row = []
        for c in range(5):
            sel = np.zeros(n, dtype=bool)
            for d in CLOSED[c]:
                sel |= col == d
            row.append(np.packbits(sel))
        masks.append(row)
    bad = 0
    for i in range(n):
        acc = masks[0][words[i][0]].copy()
        for p in range(1, m):
            np.bitwise_and(acc, masks[p][words[i][p]], out=acc)
        cnt = int(np.unpackbits(acc).sum()) - 1  # minus self
        if cnt:
            bad += cnt
    total = 0
    for x in words:
        pr = 1
        for c in x:
            pr *= wt[c]
        total += pr
    getcontext().prec = 60
    root = Decimal(total) ** (Decimal(1) / Decimal(m))
    print(f"file={path.split('/')[-1]} m={m} zones={ms} words={n} clashing_ordered_pairs={bad} "
          f"weight={total} rate={root:.9f}")


if __name__ == "__main__":
    main()
