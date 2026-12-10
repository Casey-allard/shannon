"""Reproduce the exact geometric and finite-code checks for the anchored motif."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path

from verify_four_point_cofaces import POINTS, TRIPLE, archived_orbits
from verify_record_square_skew import maximum_square_codes, orbit


def compatible(candidate, anchors):
    for anchor in anchors:
        if candidate != anchor and all((x-y) % 7 in (0, 1, 6) for x, y in zip(candidate, anchor)):
            return False
    return True


def check_neighborhood():
    anchors = [(0, 0), (2, 3), (3, 0)]
    center = (2, 1)
    for dimension in (2, 4):
        pad = (0,) * (dimension-2)
        code = [pad + a for a in anchors]
        target = pad + center
        neighborhood = [tuple((x+d) % 7 for x, d in zip(target, displacement))
                        for displacement in product((-1, 0, 1), repeat=dimension)]
        allowed = [w for w in neighborhood if compatible(w, code)]
        assert allowed == [code[2]]
        assert sum(x!=y for x, y in zip(target, allowed[0])) == 2
    print("Forced occupant at Hamming distance two in the 9- and 81-point neighborhoods.")


def check_archive():
    raw = TRIPLE.read_bytes()
    assert sha256(raw).hexdigest() == "b590c99ce2db0e832b119843e5c7fb55aea3b7e159f26c25306a213daadc88a7"
    _, reps = archived_orbits()
    x,y = reps[3106]
    assert tuple(POINTS[x]) == (0,0,2,3) and tuple(POINTS[y]) == (0,0,3,0)
    triple = json.loads(raw)
    mass = Fraction(triple["free_numerators"]["3106"], triple["den_free"])
    assert mass == Fraction(913, 1000000)
    print("Stage 22 orbit 3106, archived rooted mass", mass)


def witnessed_centers(code):
    n = len(next(iter(code)))
    centers = set()
    embeddings = 0
    for w in code:
        for i, j in permutations(range(n), 2):
            for u, v in product((-1, 1), repeat=2):
                def shift(a, b):
                    z = list(w)
                    z[i] = (z[i] + u*a) % 7
                    z[j] = (z[j] + v*b) % 7
                    return tuple(z)
                if shift(-3,0) in code and shift(-1,3) in code:
                    embeddings += 1
                    centers.add(shift(-1,1))
    return embeddings, len(centers)


def check_codes():
    codes = set(maximum_square_codes())
    assert len(codes) == 980
    counts = Counter()
    while codes:
        code = next(iter(codes))
        images = orbit(code)
        assert images <= codes
        codes.difference_update(images)
        counts[witnessed_centers(code)] += len(images)
    assert counts == {(0, 0): 588, (1, 1): 392}
    print("All 980 square maximizers: 588 avoid the motif and 392 have one witnessed center.")
    certs = Path(__file__).resolve().parents[3] / "external/c7_proof_bundle/certificates"
    for n, size in [(3,33), (4,108), (5,367)]:
        words = json.loads((certs / f"witness_k{n}_{size}.json").read_text())["words"]
        assert witnessed_centers(set(map(tuple, words))) == (0, 0)
        print(f"Bundled dimension-{n} code with {size} words: no motif.")


if __name__ == "__main__":
    check_neighborhood()
    check_archive()
    check_codes()
