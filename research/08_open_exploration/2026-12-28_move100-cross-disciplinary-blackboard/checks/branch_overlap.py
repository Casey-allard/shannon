"""Exact five-use overlap bounds and a correlated exterior witness."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from runpy import run_path
import json

if not __debug__:
    raise RuntimeError("Assertions required")

here = Path(__file__).resolve()
data = run_path(str(here.with_name('flat_profile.py')))
log = data['log']
N, M = 7**5, 367
path = here.parents[4]/'external/c7_proof_bundle/certificates/witness_k5_367.json'
C = {sum(t*7**j for j, t in enumerate(w)) for w in json.loads(path.read_text())['words']}
assert len(C) == M and min(C) >= 0 and max(C) < N


def conv(v):
    for j in range(5):
        s = 7**j
        v = [v[i]+v[i+s if i//s % 7 < 6 else i-6*s]
             + v[i-s if i//s % 7 > 0 else i+6*s] for i in range(N)]
    return v


D = 10**10


@lru_cache(None)
def root(s):
    # Return floor D*z for z^3 (z+s/D)^20 = 1.
    lo, hi = 0, D+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**3*(mid+s)**20 <= D**23:
            lo = mid
        else:
            hi = mid
    return lo


@lru_cache(None)
def power(x, n, d):
    # The float only proposes a nearby integer. The bounds are exact.
    k = int(D*(x/D)**(n/d))
    rhs = x**n * D**(d-n)
    while k**d > rhs:
        k -= 1
    while (k+1)**d <= rhs:
        k += 1
    return k


def inv(x):
    k = int(D*float(x)**(-17/3))+1
    assert Q(k, D)**3*x**17 >= 1
    return Q(k, D)


base = [int(i in C) for i in range(N)]
degrees = conv(base)
assert min(degrees) == 1 and all(degrees[i] == 1 for i in C)
moment = sum((degrees.count(d)-(M if d == 1 else 0))*inv(Q(d))
             for d in set(degrees))
assert moment < Q('17.768')
p, a = Q(17, 20), Q(95, 100)
ap = Q(power(int(a*D), 17, 20)+1, D)
L = 2*M/p-M*(ap/p+(1/p-1)*inv(a))-2*(1/p-1)*inv(a)*moment
assert L > 355
assert M**40 * 1000**115 < 355**17 * 3274**115
f = Q('.337748')
assert log(Q('3.274'))[1] < log(3)[0]+Q(6, 23)*f
print('Exterior moment upper', float(moment), 'cross energy lower', float(L))

v = [root((d-b)*D) for d, b in zip(degrees, base)]
for _ in range(20):
    v = [(9*x+root(y-x))//10 for x, y in zip(v, conv(v))]
q = sum(x*y for x, y in zip(v, conv(v)))
for n, d, bound in [(85, 99, Q('369.3')), (17, 20, Q('370.39'))]:
    terms = [power(x, n, d) for x in v]
    S = Q(sum(terms), D)
    energy = Q(q, D**2)
    assert S**(2*d) > bound**(2*d-n)*energy**n
    assert (S+Q(N, D))**(2*d) < Q(371)**(2*d-n)*energy**n
    print('Exponent', Q(n, d), 'block score in', float(bound), 'to 371')
    if n == 85:
        t = Q(28, 113)
        assert log(bound)[0] > 5*(log(3)[1]+t*f)
        assert 20*sum(z+1 for i,z in enumerate(terms) if i not in C) < sum(terms)
        h = log(M)[1]+log(20)[1]/20+Q(19, 20)*log(Q(20, 19))[1]+log(Q(N-M,M))[1]/20
        assert (log(bound)[0]-t*h)/(1-t) > 5*log(3)[1]
    else:
        assert min(terms[i]+1 for i in C)*M < power(int(a*D), n, d)*S
        assert log(371)[1] < 5*(log(3)[0]+Q(6, 23)*f)

# Normalize the witness to sum of p-th powers M, using outward rounding.
lo = int(D*(M/float(S))**(1/float(p)))-100
hi = lo+200
assert Q(lo,D)**17*(S+Q(N,D))**20 <= M**20 <= Q(hi,D)**17*S**20
core = [x if d == 1 else 0 for x,d in zip(v,degrees)]
assert sum(x>0 for x in core) == 375
potential = conv(core)
low, high = Q(997,1000)*lo/D, Q(1003,1000)*hi/D
core_energy = low**2 * Q(sum(x*y for x,y in zip(core,potential)),D**2)
core_mass = Q(sum(power((x*high.numerator+high.denominator-1)//high.denominator,17,20)+1
                  for x in core if x),D)
tail = sum(inv(low*t/D) for t,x in zip(potential,core) if not x)
cross = core_energy+2*(M-core_mass)/p-2*(1/p-1)*tail
assert cross > 355
print('Expanded core cross lower', float(cross))

# Cover all dual prices for a lower bound on the normalized count.
assert 20*sum(z+1 for i,z in enumerate(terms) if i not in C) < sum(terms)
assert (log(Q('370.39'))[0]-Q(6,23)*h)/(1-Q(6,23)) > 5*log(3)[1]
cut, g = Q('.26834'), Q('.3141')
line = log(3)[1]+cut*g
assert log(Q('370.39'))[0] > 5*line
assert (1-cut)*data['J'][0]+cut*data['H'][0] > line
assert data['H'][0] > log(3)[1]+g
print('Certified F(3) > 0.3141')
