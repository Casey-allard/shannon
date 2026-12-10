"""Certify two-way binary packet constraints using physical observation cells."""

from collections import Counter
from itertools import combinations_with_replacement, product
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
SHIFTS = ((0,0,0),(0,1,1),(2,6,3),(4,4,3),(5,2,5),(3,4,5),(1,1,0),(2,4,3))


def packet_words():
    config = json.loads((HERE.parent / "cycle3_bits/rank4_32.json").read_text())
    def lookup(site, x):
        index = sum((((x & mask).bit_count() % 2) << j)
                    for j, mask in enumerate(site["masks"]))
        return site["table"][index]
    return [tuple(lookup(site, x) for site in config["coordinates"]) for x in range(32)]


def half_books(words):
    result = []
    multiplicities = [0]*343
    for shift in SHIFTS:
        halves = [0, 0]
        for index, word in enumerate(words):
            for offset in product(range(2), repeat=3):
                a,b,c = ((w+s+v) % 7 for w,s,v in zip(word,shift,offset,strict=True))
                pos = 49*a+7*b+c
                assert not ((halves[0] | halves[1]) >> pos) & 1
                halves[index % 2] |= 1 << pos
                multiplicities[pos] += 1
        assert all(mask.bit_count() == 128 for mask in halves)
        result.append(halves)
    assert Counter(multiplicities) == {3:4, 4:16, 5:72, 6:145, 7:106}
    return result


def high_cell_rows(words, cell):
    return [(book, j) for book,shift in enumerate(SHIFTS) for j,w in enumerate(words)
            if all((u-v-s)%7 in (0,1) for u,v,s in zip(cell,w,shift,strict=True))]


def check_section_marginals(words):
    halves = [tuple(sum(w[1] == letter for w in words[b::2]) for letter in range(7))
              for b in (0,1)]
    assert halves == [(4,4,6,2,0,0,0), (0,0,0,2,4,6,4)]
    first = high_cell_rows(words, (0,0,0))
    assert first == [(0,0),(1,27),(2,2),(3,28),(4,21),(6,15),(7,14)]
    options = []
    for s in range(4):
        group = set()
        for mask in range(16):
            hist = [0]*7
            for book, j in first:
                if book//2 == s:
                    b = book % 2
                    a = (j % 2) ^ ((mask >> b) & 1)
                    half = b ^ ((mask >> (2+a)) & 1)
                    shift = SHIFTS[2*s+a][1]
                    for i,count in enumerate(halves[half]):
                        hist[(i+shift) % 7] += count
            group.add(tuple(hist))
        options.append(group)
    assert [len(g) for g in options] == [6,6,4,6]
    best = 112
    for groups in product(*options):
        hist = list(map(sum, zip(*groups, strict=True)))
        best = min(best, max(hist[i] + hist[(i+1)%7] for i in range(7)))
    assert best == 34

    # Each tuple of indices specifies a multiset of seven translated half-book histograms.
    cyclic = [tuple(h[(i-s)%7] for i in range(7)) for h in halves for s in range(7)]
    uniform = []
    for choices in combinations_with_replacement(range(14), 7):
        if all(sum(cyclic[j][i] for j in choices) == 16 for i in range(7)):
            uniform.append(choices)
    assert uniform == [tuple(range(7)), tuple(range(7,14))]
    second = high_cell_rows(words, (0,0,6))
    assert len(second) == 7
    assert dict(first)[0] == 0 and dict(first)[1] == 27
    assert dict(second)[0] == 27 and dict(second)[1] == 27


def rectangle(left, right):
    return sum(right << (343*i) for i in range(343) if left & (1 << i))


def sector_masks(books, switch):
    pair = books[2*switch:2*switch+2]
    rects = {(a,b,p,q): rectangle(pair[b][a ^ p], pair[a][b ^ q])
             for a,b,p,q in product(range(2), repeat=4)}
    result = []
    for mask in range(16):
        once = twice = 0
        for a,b in product(range(2), repeat=2):
            p = (mask >> b) & 1
            q = (mask >> (2+a)) & 1
            cell = rects[a,b,p,q]
            assert not (twice & cell)
            twice |= once & cell
            once |= cell
        assert once.bit_count() + twice.bit_count() == 1024*64
        result.append((once, twice))
    return result


def combine_sectors(x, y):
    x1,x2 = x
    y1,y2 = y
    return (x1 | y1, x2 | y2 | (x1 & y1),
            (x2 & y1) | (x1 & y2), (x2 & y2).bit_count())


def scan_polarities():
    books = half_books(packet_words())
    sectors = [sector_masks(books, s) for s in range(4)]
    left = [combine_sectors(x,y) for x,y in product(sectors[0],sectors[1])]
    right = [combine_sectors(x,y) for x,y in product(sectors[2],sectors[3])]
    smallest = 4096*64
    best = None
    for i,(a1,a2,a3,a4) in enumerate(left):
        for j,(b1,b2,b3,b4) in enumerate(right):
            # (a+b-3)_+ = (a-3)_+ + (b-3)_+ + sum_{s=1}^3 [a>=s][b>=4-s].
            excess = a4 + b4 + (a1 & b3).bit_count() + (a2 & b2).bit_count() + (a3 & b1).bit_count()
            if excess < smallest:
                smallest = excess
                best = (i//16, i%16, j//16, j%16)
    return smallest, best


def main():
    check_section_marginals(packet_words())
    print("One first observation forces an adjacent count of at least 34 for the fixed translations.")
    print("Two first observations conflict for all choices of opposite translations.")
    number, polarity = scan_polarities()
    assert (number, polarity) == (9534, (11,4,10,10))
    print(f"Across 65536 polarities, minimum excess is {number} at {polarity}.")
    print(f"A seventh heptagon check retains at most {4096 - (number+63)//64} of 4096 messages.")


if __name__ == "__main__":
    main()
