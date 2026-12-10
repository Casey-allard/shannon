"""Expand and physically verify the 3,430-word two-layer witness from its ten syndromes."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path

PLANE = [0,1,2,4,7,14,29]
EXTRA = [0,0,0,1,0,0,0]
SYNDROME_IDS = [0,578,32,677,177,276,653,482,202,554]
ROWS = [[1]*7,[p//7 for p in PLANE],[p%7 for p in PLANE],EXTRA]


def rank_mod7(rows):
    rows = [r.copy() for r in rows]
    rank = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(rank,len(rows)) if rows[i][col]),None)
        if pivot is None:
            continue
        rows[pivot],rows[rank] = rows[rank],rows[pivot]
        inv = pow(rows[rank][col],-1,7)
        rows[rank] = [x*inv%7 for x in rows[rank]]
        for i,row in enumerate(rows):
            if i != rank:
                rows[i] = [(x-row[col]*y)%7 for x,y in zip(row,rows[rank],strict=True)]
        rank += 1
    return rank


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write-words',type=Path,help='write all physical rows in lexicographic order')
    args = parser.parse_args()
    assert rank_mod7(ROWS) == 4
    targets = {(3*(i//343),i%343//49,i//7%7,i%7) for i in SYNDROME_IDS}
    offsets = {(a,b,c,d): [] for a,b,c,d in targets}
    # Enumerate the physical words themselves. Group the two halves by syndrome
    # and match their sums rather than relying on a choice of free coordinates.
    rows = []
    for start,end in [(0,3),(3,7)]:
        half = {}
        for w in product(range(7), repeat=end-start):
            syn = tuple(sum(a*b for a,b in zip(row[start:end],w,strict=True))%7 for row in ROWS)
            half.setdefault(syn,[]).append(w)
        rows.append(half)
    for s,left in rows[0].items():
        for target in targets:
            rest = tuple((a-b)%7 for a,b in zip(target,s,strict=True))
            offsets[target].extend(x+y for x in left for y in rows[1].get(rest,()))
    assert {len(words) for words in offsets.values()} == {343}
    words = sorted(w for orbit in offsets.values() for w in orbit)
    assert len(words) == len(set(words)) == 3430
    assert Counter(sum(w)%7 for w in words) == {0:1715,3:1715}
    for axis in range(7):
        assert len({w[:axis]+w[axis+1:] for w in words}) == len(words)

    # Two physical heptagon words are confusable exactly when these unit cells overlap.
    cells = bytearray(7**7)
    for w in words:
        corners = [0]
        for x in w:
            corners = [7*p+y for p in corners for y in (x,(x+1)%7)]
        for q in corners:
            assert not cells[q]
            cells[q] = 1
    assert sum(cells) == 3430*128
    raw = ''.join(' '.join(map(str,w))+'\n' for w in words).encode()
    digest = sha256(raw).hexdigest()
    assert digest == 'b12ef3dc4403d1e4eaf024e70d1095a69a919d21b160eb9d34719184ca0dbdc0'
    bundled = Path(__file__).with_name('coset_3430.txt')
    if not args.write_words:
        assert bundled.read_bytes() == raw
    if args.write_words:
        args.write_words.write_bytes(raw)
    print('3430 physically independent words, 1715 per layer, injective projection on every six-axis subset')
    print('physical row list SHA-256',digest)


if __name__ == '__main__':
    main()
