"""Exact controls for the strip of rare outputs and prefix bounds."""
import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

root = Path(__file__).resolve().parents[4]
words = json.loads((root/'external/c7_proof_bundle/certificates/witness_k5_367.json').read_text())['words']
assert len(words) == 367 and all(len(x)==5 and all(0<=a<7 for a in x) for x in words)
assert all(any((a-b)%7 in (2,3,4,5) for a,b in zip(x,y)) for x,y in combinations(words,2))
D, t = F(7,2), F(94,100)
assert D**94 < F(32588,10000)**100
assert 1+t*(D-1) > F(3318,1000)
# r in (3.2578,3.258), t^5 > .733. Use e^.015 < 1/(1-.015).
assert F(32578,10000)**5 < 367 < F(3258,1000)**5 and t**5>F(733,1000)
assert (D/F(3258,1000))**733*(F(32578,33180))**2000 > F(1000,985)**1000
print('367 words, 67161 pairs and rare-component margin verified')
for q,base in [(5,[(j,2*j%5) for j in range(5)]),
               (7,[(7*j//10,7*((3*j)%10)//10) for j in range(10)])]:
    B = len(base)
    C = [(x,y,(a+x)%q,(b+y)%q) for x,y in base for a,b in base]
    for bits in product(range(2), repeat=4):
        sites = [i for i,h in enumerate(bits) if h]
        counts = Counter(tuple((x[i]+e)%q for i,e in zip(sites,noise))
                         for x in C for noise in product(range(2),repeat=len(sites)))
        mu = F(len(C),1)/F(q,2)**len(sites)
        gamma = sum(a*a for a in counts.values())/mu**2/q**len(sites)
        assert max(F(q,2)**sum(bits[:2*j])/B**j for j in range(3)) <= gamma <= max(counts.values())/mu
    print(q,'all block prefix checks passed')
