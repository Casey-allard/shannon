"""Exact orbit exponents, list incidences and the scope of the 367 control."""
import json
from itertools import combinations, product
from pathlib import Path
from collections import Counter

for x,j in product(range(7),repeat=2):
    assert ((7-j)*x+2*j*x)%7 == j*x%7
for x,y in product(range(7),repeat=2):
    # Seven character sum at a nonzero difference has each exponent once.
    assert sorted((j*(x-y))%7 for j in range(7)) == ([0]*7 if x==y else list(range(7)))

A = json.loads((Path(__file__).resolve().parents[4] /
    'external/c7_proof_bundle/certificates/witness_k5_367.json').read_text())['words']
assert len(A)==367 and 11*33 < len(A)
boxes=Counter(tuple((x+b)%7 for x,b in zip(a,bits))
              for a in A for bits in product(range(2), repeat=5))
assert len(boxes)==367*32 and max(boxes.values())==1
counts=[sum((x[j]-s*x[i])%7==r for x in A)
        for i,j in combinations(range(5),2) for s in (2,3,4,5) for r in range(7)]
assert min(counts)==48
print("All seven modes. Disjoint boxes:",len(boxes),"Minimum original phase count:",min(counts))
