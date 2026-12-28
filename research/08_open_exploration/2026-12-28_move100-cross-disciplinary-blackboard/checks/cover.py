"""Exact block cover. Supply Champagne's pinned iter.json to check inclusion."""
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Assertions required")

def tile(x, step):
    assert type(x) is int and 0 <= x < 7**5
    axes = [[(x//p+d)%7*p for d in (0, step)] for p in (1, 7, 49, 343, 2401)]
    return {sum(y) for y in product(*axes)}

def library(path):
    data = Path(path).read_bytes()
    assert sha256(data).hexdigest() == 'dad90ea64e743179d330dd71f912039b5b73c518c6a666e78426b9ceadfa4013'
    return json.loads(data)

def main():
    lines = (Path(__file__).resolve().parents[1]/'data/cover372.txt').read_text().splitlines()
    D = int(lines[0])
    weight = Counter()
    for line in lines[1:]:
        center, w = map(int, line.split())
        assert w > 0
        group = tile(center, -1)
        assert len(group) == 32
        for x in group:
            weight[x] += w
    assert D > 0 and sum(weight.values()) == 32*372*D
    allowed = {x for x,w in weight.items() if w >= D}
    assert len(allowed) == 6163
    assert 372*10**30 < 3266696**5
    print('PASS exact cover cost 372 on 6163 allowed blocks')
    if len(sys.argv) == 2:
        d = library(sys.argv[1])
        a = set().union(*d['seed'].values(), *(t for t in d['public'] if type(t[0]) is int))
        assert len(a) == 1017 and a <= allowed
        touched = set()
        for x in a:
            axes = [[(x//p+d)%7*p for d in (-1,0,1)] for p in (1,7,49,343,2401)]
            touched.update(map(sum, product(*axes)))
        assert len(touched) == 7**5
        print('PASS 1017 external blocks covered, no isolated addition')
    else:
        assert len(sys.argv)==1
        print('Supply iter.json to also verify external inclusion')

if __name__ == '__main__':
    main()
