"""Exact finite control for simultaneous masking, Hamming separation and a parity spike."""

from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path


COLUMNS = [(4,3,6), (1,1,3), (1,3,5), (0,4,6), (1,4,5), (3,5,6), (0,2,1),
           (1,6,0), (0,2,5), (3,6,1), (2,0,0), (1,4,1), (5,4,5)]


def dot(x, y):
    return sum(a*b for a,b in zip(x,y)) % 7


def extend(x, y):
    return (x, y, (x+y) % 7, (x+2*y) % 7)


def main():
    path = Path(__file__).resolve().parents[3] / "external/c7_proof_bundle/certificates/witness_k2_10.json"
    base = list(map(tuple, json.loads(path.read_text())["words"]))
    for u, v in combinations(base, 2):
        assert any((x-y) % 7 not in (0,1,6) for x,y in zip(u,v))
    for x,y in product(range(7), repeat=2):
        assert (x,y) == (0,0) or sum(c!=0 for c in extend(x,y)) >= 3
    keys = list(product(range(7), repeat=3))
    words = []
    differences = Counter(tuple((x-y)%7 for x,y in zip(w,z)) for w,z in product(base, repeat=2))
    for u in keys:
        shift = tuple(dot(u,c) for c in COLUMNS)
        if any(u):
            assert sum(x!=0 for x in shift[4:]) >= 3
            assert any(x not in (0,1,6) for x in shift[4:])
        for w in base:
            payload = tuple((a+b)%7 for a,b in zip(extend(*w),shift[:4]))
            raw = payload + shift[4:]
            words.append(raw + (sum(raw)%7,))
    assert len(set(words)) == len(words) == 3430
    for i,j in combinations(range(14),2):
        marginal = Counter((w[i],w[j]) for w in words)
        assert len(marginal) == 49 and set(marginal.values()) == {70}
    assert all((sum(w[:-1])-w[-1]) % 7 == 0 for w in words)
    energy = sum(count**2 for count in differences.values())
    print("3430 independent words, length 14, Hamming distance >=3.")
    print("All 91 coordinate pairs exactly uniform; full-support active coefficient 1.")
    print(f"Base raw energy {energy}; product energy {len(keys)**3*energy} by injectivity.")


if __name__ == "__main__":
    main()
