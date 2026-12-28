"""Exact checks for Move 97. Run with python3 -B -W error."""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import json
import sys

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
sys.path.insert(0, str(ROOT / "scripts"))
from calibration_suite import c5_nonlinear_keyed_flat_4d


def distances(x, y, q):
    return tuple(min((a-b) % q, (b-a) % q) for a, b in zip(x, y))


def allowed(x, y, q, selected):
    ds = distances(x, y, q)
    return max(ds) >= 2 and (3 in ds or 1 not in ds or
                            any(d == 2 and i not in selected for i, d in enumerate(ds)))


def check_axis(q):
    for n in range(q+1):
        for a in combinations(range(q), n):
            if any((x-y) % q in (1,q-1) for x,y in combinations(a,2)):
                continue
            box = {(i+j)%q for i in a for j in (-1,0,1)}
            assert (q//2)*len(box) >= q*n
            for x,y in combinations(a,2):
                assert (min((x-y)%q,(y-x)%q) <= 2) == bool(
                    {(x+j)%q for j in (-1,0,1)} & {(y+j)%q for j in (-1,0,1)})


def maximum(words, q, selected):
    # Exhaustive clique search in the allowed graph, with no tensor assumptions.
    masks = [sum(1 << j for j, y in enumerate(words)
                 if i != j and allowed(x, y, q, selected))
             for i, x in enumerate(words)]
    def extend(bits):
        best = 0
        while bits.bit_count() > best:
            low = bits & -bits
            bits ^= low
            best = max(best, 1 + extend(bits & masks[low.bit_length()-1]))
        return best
    # On a whole ambient power translation permits fixing the zero word.
    if len(words) == q**len(words[0]):
        return 1 + extend(masks[0])
    return extend((1 << len(words))-1)


def matchings():
    source = ROOT / "external/c7_proof_bundle/certificates/witness_k5_367.json"
    code = [tuple(x) for x in json.loads(source.read_text())["words"]]
    assert len(set(code)) == len(code) == 367
    assert all(len(x)==5 and set(x) <= set(range(7)) for x in code)
    used = [set() for _ in range(5)]
    for x,y in combinations(code,2):
        ds = distances(x,y,7)
        assert max(ds) >= 2
        if max(ds) == 2 and ds.count(2) == 1 and 1 in ds:
            u = used[ds.index(2)]
            if x not in u and y not in u:
                u.update([x,y])
    sizes = [len(u)//2 for u in used]
    assert min(sizes) >= 155
    print("367-word singleton matchings", sizes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for q in (5,7):
        check_axis(q)
        w = list(product(range(q), repeat=2))
        answers = [maximum(w, q, set(range(k))) for k in range(3)]
        assert answers == ([5,4,4] if q == 5 else [10,9,9])
        print("Square maxima by selected dimension", q, answers)
    w = list(c5_nonlinear_keyed_flat_4d())
    assert len(w)==25 and all(max(distances(x,y,5))>=2 for x,y in combinations(w,2))
    for k in range(5):
        values = [maximum(w,5,J) for J in combinations(range(4),k)]
        assert max(values) <= 2**k * [25,11,5,2,1][k]
        print("Keyed pentagon", k, values)
    matchings()
    # t<10/3 and R>3.17 from M96. Even the cube yields the needed strict margin.
    assert (Q(10,3)/Q("3.17"))**3 < Q(33,27)
    assert (Q(10,3)/Q("3.17"))**5 < Q(367,212)
    print("PASS")
