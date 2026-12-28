"""Integer upper bounds for free choices of a pivot pattern per message."""
from itertools import product
from fractions import Fraction as F
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")

root = next(p for p in Path(__file__).resolve().parents if (p/'lakefile.toml').is_file())
# Scale each used factor by 1000. 554/1000 < u < 555/1000.
scale = 1000
def cubic(x):
    return 8*x**3-4*x*x-4*x+1


a, b = F(".9009688679"), F(".9009688680")
assert cubic(a) < 0 < cubic(b)
assert 554*2*b < scale < 555*2*a


def maxima(words, width):
    # Store the largest mass for each pattern of ignored (-), observed
    # zero (0) and observed one (1) positions.
    out = {}
    def visit(weights, prefix):
        if len(prefix) == width:
            out[prefix] = max(out.get(prefix, 0), sum(weights.values()))
            return
        first = {}
        for x, weight in weights.items():
            first.setdefault(x[1:], [0]*7)[x[0]] += weight
        totals = {x: sum(row) for x, row in first.items()}
        visit(totals, prefix+'-')
        for a in range(7):
            obs0, obs1, pivot = {}, {}, {}
            for x, row in first.items():
                neighbors = row[a-1]+row[(a+1)%7]
                v = scale*(totals[x]-row[a])-554*neighbors
                if v:
                    obs0[x] = v
                if neighbors:
                    obs1[x] = 555*neighbors
                if row[a]:
                    pivot[x] = scale*row[a]
            for child, bit in ((obs0,'0'), (obs1,'1'), (pivot,'1')):
                if child:
                    visit(child, prefix+bit)
    visit({tuple(x): 1 for x in words}, '')
    return out


def check(size, width):
    path = root/'external/c7_proof_bundle/certificates'/f'witness_k{width}_{size}.json'
    words = json.loads(path.read_text())['words']
    assert len(set(map(tuple, words))) == len(words) == size
    bounds = maxima(words, width)
    tested = 0
    for pattern in product('-+', repeat=width):
        j = pattern.count('+')
        if not j:
            continue
        total = sum(v for key, v in bounds.items()
                    if all((x=='-') == (y=='-') for x,y in zip(key,pattern)))
        assert 1000*total < 871*size*scale**j
        tested += 1
    assert tested == 2**width-1
    print(f"PASS menu: {size} words, all {tested} blocks below 871/1000")


if __name__ == '__main__':
    for width, size in enumerate([108,367],4):
        check(size, width)
