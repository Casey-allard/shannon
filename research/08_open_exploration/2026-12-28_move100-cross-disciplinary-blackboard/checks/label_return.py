"""One-sided exact certificate on the 367-word seed. Integer arithmetic only."""
from collections import defaultdict
from itertools import product, combinations
from pathlib import Path
import json
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")
root = next(p for p in Path(__file__).resolve().parents if (p/"lakefile.toml").exists())
C = json.loads((root/"external/c7_proof_bundle/certificates/witness_k5_367.json").read_text())["words"]
m = len(C)
assert m == 367 and all(len(x)==5 and all(0<=a<7 for a in x) for x in C)
assert all(any(2 <= (a-b)%7 <= 5 for a,b in zip(x,y)) for x,y in combinations(C,2))

# 2 cos(pi/7) is the root above 3/2 of x^3-x^2-2x+1.
B = 10**12
lo = 1801937735804
hi = lo+1
def cubic(x):
    return x**3-B*x*x-2*B**2*x+B**3
assert cubic(lo)<0<cubic(hi)
lower = [lo**i*B**(5-i) for i in range(6)]
upper = [hi**i*B**(5-i) for i in range(6)]
rows = defaultdict(list)
noise = list(product((-1,0,1), repeat=5))
for i,x in enumerate(C):
    for z in noise:
        rows[tuple((a+b)%7 for a,b in zip(x,z))].append((i,z.count(0)))
assert len(rows)==7**5

S = 2**31
K = np.zeros((m,m), dtype=np.uint64)
for row in rows.values():
    den = (lo+2*B)**5*sum(lower[w] for i,w in row)
    for i,w in row:
        for j,v in row:
            K[i,j] += np.uint64((S*upper[w]*upper[v]+den-1)//den)

def check(A):
    # Python int sums give an independent pre-multiplication overflow bound.
    assert all(S<=sum(map(int,row))<=S+S//100 for row in A)
    assert (S+S//100)**2+S<2**64

def mul(A,B):
    check(A)
    check(B)
    return (A @ B + np.uint64(S-1)) // np.uint64(S)

K2 = mul(K,K)
K4 = mul(K2,K2)
K6 = mul(K4,K2)
K12 = mul(K6,K6)
check(K12)
excess = m*int(K12.diagonal().max())-S
assert excess*13**12 < S*11**12
print("367 rows, 16807 outputs. Upper bound for 367 max diag(K^12)-1:", excess, "/", S)
