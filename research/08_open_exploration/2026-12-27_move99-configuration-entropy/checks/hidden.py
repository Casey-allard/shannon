"""Exact finite replays for G24 counts, resampling, prefix and noisy channels."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb, prod

if not __debug__:
    raise RuntimeError("Run without -O")


def verify(u):
    v = 1-u
    pi = [Q(1), v*v, (1-v*v)**2]
    rho = sum(pi)/3
    lam = sum((x-rho)**2 for x in pi)/(3*rho*(1-rho))
    for bit in [0, 1]:
        weights = pi if bit else [1-x for x in pi]
        assert sum(w*(p-rho) for w,p in zip(weights,pi)) == (
            sum(weights)*lam*(bit-rho))
    a = Q(2, 5)
    b = a+(1-2*a)/u
    assert 0<a<b<1 and v*a+u*b == 1-a

    # Offsets from t. Compare exact, pre-rounding laws.
    def counts(offset, endpoints):
        return {offset+i: comb(endpoints,i)*u**i*v**(endpoints-i)
                for i in range(endpoints+1)}

    def law(*marginals):
        return {key:prod(p[j] for p,j in zip(marginals,key))
                for key in product(*marginals)}

    def fires(w):
        return w[0] == 0 and min(w[1:]) >= 0

    extra = {0:1-u/(2-u), 1:u/(2-u)}
    fixed = counts(0,0)
    two = counts(-1,2)
    special = [law(fixed,extra,extra), law(counts(0,2),extra,extra),
               law(fixed,two,two)]
    low, middle, high = [counts(i,1) for i in (-2,0,1)]
    back = set(law(high,middle,middle)) | set(law(middle,low,two)) | set(law(middle,two,low))
    assert not any(map(fires,back))
    for target, dist in zip(pi,special):
        assert sum(dist.values()) == 1
        assert {w:p/target for w,p in dist.items() if fires(w)} == special[0]
        assert all(w in back for w in dist if not fires(w))


def prefix():
    # Compare sampling until r then half-thinning with its rank expansion.
    weights = (11,-8,7,-5,4,-1)
    r = 2
    indices = range(len(weights))

    def score(head,tail):
        delta = sum(weights[i] for i in head)+2*sum(weights[i] for i in tail)-4
        return int(delta>0)-int(delta<0)

    def mean(head):
        rest = range(head[-1]+1,len(weights))
        return sum(Q(score(head,tail),2**len(rest)) for m in range(len(rest)+1)
                   for tail in combinations(rest,m))

    for t in (Q(1,4),Q(1,2),Q(1)):
        direct = 0
        for bits in product((0,1),repeat=len(weights)):
            p = Q(1)
            chosen = []
            for i,bit in enumerate(bits):
                rate = t if len(chosen)<r else Q(1,2)
                p *= rate if bit else 1-rate
                if bit:
                    chosen.append(i)
            if len(chosen)>=r:
                direct += p*score(chosen[:r],chosen[r:])
        expanded = sum(t**r*(1-t)**(head[-1]+1-r)*mean(head)
                       for head in combinations(indices,r))
        assert direct == expanded
        if t == 1:
            assert direct == mean(tuple(range(r))) > 0


for prob in (Q(55495,100000),Q(55496,100000),Q(2,3)):
    verify(prob)
prefix()
print("PASS: hidden block counts, resampling eigenvalue, noisy rows, ordered prefix")
