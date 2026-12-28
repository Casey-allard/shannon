"""Read the covering certificate directly, independently of how signs were found."""
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Run without -O")

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p/"lakefile.toml").exists())
B = json.loads((ROOT/"external/c7_proof_bundle/certificates/witness_k3_33.json").read_text())["words"]
assert len(B) == 33 and all(len(w) == 3 and set(w) <= set(range(7)) for w in B)


def near(a, b):
    return abs(a-b) in (0,1,6)


assert all(not all(map(near,v,w)) for v,w in combinations(B,2))
seen = set()
for line in (HERE.parent/"data/edge_signs.txt").read_text().splitlines():
    u,v,w,signs = line.split()
    i,a,b = int(u),int(v),int(w)
    assert (i,a,b) not in seen
    seen.add((i,a,b))
    assert len(signs) == 33 and set(signs) <= {'+','-'}
    j,k = sorted({0,1,2} - {i})
    count = 0
    for x in product(range(7),repeat=3):
        if x[j] not in (a,(a+1)%7) or x[k] not in (b,(b+1)%7):
            continue
        count += 1
        for y,s in zip(B,signs):
            if x[i] in (y[i],(y[i]+(1 if s=='+' else -1))%7) and all(map(near,x,y)):
                break
        else:
            raise AssertionError((i,a,b,x))
    assert count == 28
assert seen == set(product(range(3),range(7),range(7)))
rho4 = (33*Fraction(2,7)**3)**4 * Fraction(3,2)**3
assert rho4 > 1
print(f"PASS: cube code, {len(seen)} edge assignments, {28*len(seen)} inputs, rho^4={rho4}")
