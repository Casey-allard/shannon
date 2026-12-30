"""Exact local certificates for KELLER_CLOSURE.md. No asymptotic extrapolation."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("enable assertions")

# Derived phase bytes from Josh Clune's verified_clique.lean, dc392b3da.
# Index and output are respectively high and low bits, site 1 least significant.
phase = bytes.fromhex("""
0004b5d5d8be04060206d3b3b8de0002
2024f59598fe2426222693f3f89e2022
cdcfa5c3ceaecfcbc9cbc5a3a8c8cdc9
aba9a3c5c8a8a9adafadc3a5aeceabaf
1b1913757818191d1f1d73151e7e1b1f
1d1f75131e7e1f1b191b157378181d19
404495f5f89e44464246f39398fe4042
0004b5d5d8be04060206d3b3b8de0002
404495f5f89e44464246f39398fe4042
6064d5b5b8de64666266b3d3d8be6062
cbc9c3a5a8c8c9cdcfcda3c5ceaecbcf
adafc5a3aeceafaba9aba5c3c8a8ada9
7d7f15737e1e7f7b797b751318787d79
7b7973151878797d7f7d13757e1e7b7f
6064d5b5b8de64666266b3d3d8be6062
2024f59598fe2426222693f3f89e2022
""")
assert len(phase)==256
for x,y in combinations(range(256),2):
    assert (x^y) & ~(phase[x]^phase[y])
for x,i in product(range(256),range(8)):
    delta = phase[x]^phase[x^(1<<i)]
    assert delta and not (delta & (1<<i))
print("Keller: 32640 pair witnesses and 2048 directed bit flips")

def digits(s):
    return tuple(map(int,s))


def add(a,b,k=1):
    return tuple((u+k*v)%7 for u,v in zip(a,b))


H = list(map(digits, "1000 0100 0010 0001 1024 6314 0522 3325".split()))
zero,t,q,r = map(digits, ("0000","6542","0333","1000"))


def syn(x):
    return tuple(sum(a*b for a,b in zip(x,row))%7 for row in zip(*H))


S = defaultdict(list)
for x in product((-1,0,1),repeat=8):
    S[syn(x)].append(sum(a!=0 for a in x))
assert len(S)==2327 and S[zero]==[0]
assert t not in S and all(add(q,t,b) not in S for b in (-1,0,1))
assert add(r,q,-1) in S
for sigma in (-1,1):
    for b in (-1,1):
        assert add(add(zero,r,sigma),t,b) in S
        for h in H:
            assert add(add(zero,t,b),h,-sigma) in S
for i,j in combinations(range(7),2):
    if (i-j)%7 in (1,6):
        continue
    labels = [zero if k==i else q if k==j else r for k in range(7)]
    for k in range(7):
        assert add(labels[k],labels[(k+1)%7],-1) in S
print("Marker: 6561 differences, 2327 images, both signs on every site")

assert syn((0,1,0,0,0,0,2,0))==add(zero,q,-1)
d = syn((-1,0,0,-1,0,0,0,0))
assert add(d,t,-1) not in S
assert sorted(S[d])==[2,7]
s = Q(57,100)
assert s**2+s**7<1
print("Two-site probes: zero field and unit-step field s^2+s^7 on bit zero")
