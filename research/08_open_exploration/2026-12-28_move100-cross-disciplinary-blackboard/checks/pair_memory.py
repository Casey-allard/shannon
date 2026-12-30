"""Exact reslicing and constants for PAIR_MEMORY. No floating point decisions."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path
import json

if not __debug__:
    raise RuntimeError("Assertions required")

here = Path(__file__).resolve()
log = run_path(str(here.with_name('flat_profile.py')))['log']
words = json.loads((here.parents[4]/'external/c7_proof_bundle/certificates/witness_k5_367.json').read_text())['words']
M = 367
assert len(words) == M and all(len(x)==5 and all(j in range(7) for j in x) for x in words)
offsets = list(product((-1, 0, 1), repeat=5))
S = set(map(tuple, words))
assert len(S) == M
assert sum(tuple((i+d)%7 for i,d in zip(w,v)) in S for w in S for v in offsets) == M

scale = 10**10


def power(k, n):
    target = k**n*scale**17
    l, h = 0, scale*(k+1)**3
    while h-l > 1:
        mid = (l+h)//2
        if mid**17 <= target:
            l = mid
        else:
            h = mid
    return Q(l, scale), Q(h, scale)


def prefix(k):
    c = Counter(tuple(w[:k]) for w in words)
    bounds = {v:power(v,20) for v in set(c.values())}
    pairs = Counter((v,c[b]) for a,v in c.items()
                    for d in product((-1,0,1),repeat=k)
                    if (b:=tuple((i+j)%7 for i,j in zip(a,d))) in c)
    return [sum(count*bounds[v][j]*bounds[w][j] for (v,w),count in pairs.items())
            for j in (0,1)]


x, y = prefix(3), prefix(2)
q = [x[i]*y[i] for i in (0,1)]
z = power(M,40)
first_lo, first_hi = q[0]/z[1], q[1]/z[0]
last_lo, last_hi = M**2/first_hi, M**2/first_lo
assert Q('515.63') < first_lo < first_hi < Q('515.64')
assert Q('261.20') < last_lo < last_hi < Q('261.21')
print('Resliced means',float(first_lo),float(last_lo),'geometric mean',M)

# Use T>3.31, u<.56 from cos(pi/7) > .9. A tighter cosine
# bracket for the former is already checked in flat_profile.
delta = Q(1,10**6)
assert 7*delta/(2*Q('3.31')*(1-Q('.56'))) < Q('.0016')**2
assert Q('.0016')+Q('.001')+delta < Q('.003')
e = Q('.003')
binary = -e*log(e)[0]-(1-e)*log(1-e)[0]
margin = log(Q('3.31'))[0]-delta-log(3)[1]-binary-e*log(Q(7,3))[1]
assert margin > Q('.07')
print('Memory coefficient exceeds 0.07:',float(margin))
