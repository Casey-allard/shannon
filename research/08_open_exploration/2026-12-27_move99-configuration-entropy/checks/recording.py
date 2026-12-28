"""Exact replay tests on C7 and exact binary-mixture identities."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O")

V = set(range(7))


def replay(K, membership, limit):
    remaining = set(V)
    recorded = set()
    loads = dict.fromkeys(V,0)
    while len(remaining)>2:
        v = max(remaining,key=lambda v:(sum(K[v,w] for w in remaining if w!=v),-v))
        remaining.remove(v)
        if v in membership:
            recorded.add(v)
            for w in remaining:
                loads[w]+=K[v,w]
            remaining={w for w in remaining if loads[w]<=limit}
    return recorded,remaining


tests=0
for s in [F(3,5),F(2,3),F(1)]:
    P = {(v,w):F(0) for v in V for w in V}
    for e in V:
        for a,b in product((0,1),repeat=2):
            P[(e+a)%7,(e+b)%7]+=(1 if a==b else 2*s)/(14*(1+2*s))
    K = {pair:val*7*(1+2*s) for pair,val in P.items()}
    assert all(K[v,w] == (1 if v==w else s if (v-w)%7 in (1,6) else 0)
               for v,w in P)
    for mask in range(128):
        S = {v for v in V if mask>>v&1}
        for cap in (0,s,2*s):
            if any(sum(K[v,w] for w in S if v!=w)>cap for v in S):
                continue
            record,last = replay(K,S,cap)
            assert S<=record|last and record<=S
            assert replay(K,record,cap)==(record,last)
            tests+=1
print("PASS: exact edge mixture at three weights and",tests,"record replays")
