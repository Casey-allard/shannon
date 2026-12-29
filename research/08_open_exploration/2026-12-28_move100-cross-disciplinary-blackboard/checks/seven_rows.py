"""Rational certificates for signed sums touching at most eight notes."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import prod

# Counts of 1,-1,2,-2 in a character, then coefficient in trillionths.
DUAL = {
    1: [
    ],
    2: [
        (1, 0, 0, 0, 22708859964),
        (0, 0, 1, 0, 34712535609),
    ],
    3: [
        (0, 0, 1, 0, 16297980220),
        (1, 1, 0, 0, 6540947960),
        (1, 0, 1, 0, 53834285056),
        (2, 1, 0, 0, 2985182245),
        (1, 1, 1, 0, 4259529937),
    ],
    4: [
        (1, 0, 0, 0, 1171090143),
        (0, 0, 1, 0, 11991393811),
        (1, 1, 0, 0, 12732339897),
        (1, 0, 1, 0, 42814682558),
        (2, 1, 0, 0, 17042351642),
        (2, 0, 1, 0, 19168398587),
        (1, 1, 1, 0, 22832998074),
        (2, 2, 0, 0, 5136960128),
        (2, 1, 1, 0, 2163031464),
    ],
    5: [
        (0, 0, 1, 0, 5922516352),
        (1, 1, 0, 0, 9037399091),
        (1, 0, 1, 0, 24949700060),
        (2, 1, 0, 0, 18760068333),
        (2, 0, 1, 0, 18479204120),
        (1, 1, 1, 0, 33376911265),
        (3, 1, 0, 0, 8301827308),
        (3, 0, 1, 0, 3948669708),
        (2, 2, 0, 0, 10118476578),
        (2, 1, 1, 0, 26018758848),
        (2, 1, 0, 1, 8219955466),
        (3, 2, 0, 0, 3102575226),
        (2, 2, 1, 0, 5191702906),
    ],
    6: [
        (1, 0, 0, 0, 471497111),
        (0, 0, 1, 0, 2475083195),
        (1, 1, 0, 0, 7252677408),
        (1, 0, 1, 0, 11534969824),
        (2, 1, 0, 0, 18189025113),
        (2, 0, 1, 0, 11968793976),
        (1, 1, 1, 0, 26389408758),
        (3, 1, 0, 0, 14912441408),
        (3, 0, 1, 0, 4914954385),
        (2, 2, 0, 0, 16676858204),
        (2, 1, 1, 0, 30444367570),
        (2, 1, 0, 1, 12182996016),
        (4, 1, 0, 0, 5714405116),
        (3, 2, 0, 0, 15105172564),
        (3, 1, 1, 0, 7784488266),
        (3, 1, 0, 1, 2399279785),
        (2, 2, 1, 0, 20784866408),
        (4, 2, 0, 0, 2355950133),
        (3, 3, 0, 0, 1805878067),
        (3, 2, 1, 0, 1288593016),
        (3, 2, 0, 1, 1812990943),
    ],
    7: [
        (1, 0, 0, 0, 534435694),
        (0, 0, 1, 0, 1244251611),
        (1, 1, 0, 0, 5022072346),
        (1, 0, 1, 0, 6240888453),
        (2, 1, 0, 0, 13482026632),
        (2, 0, 1, 0, 7875564353),
        (1, 1, 1, 0, 17647722016),
        (3, 1, 0, 0, 11440143270),
        (3, 0, 1, 0, 4014354992),
        (2, 2, 0, 0, 15981911168),
        (2, 1, 1, 0, 27428744541),
        (2, 1, 0, 1, 9388091554),
        (4, 1, 0, 0, 8245315404),
        (3, 2, 0, 0, 21205370008),
        (3, 1, 1, 0, 14841278473),
        (3, 1, 0, 1, 3267800435),
        (2, 2, 1, 0, 30393711581),
        (5, 1, 0, 0, 2067685869),
        (4, 2, 0, 0, 9449032956),
        (4, 1, 1, 0, 3554909699),
        (4, 1, 0, 1, 454063536),
        (3, 3, 0, 0, 5800510760),
        (3, 2, 1, 0, 15591979928),
        (3, 2, 0, 1, 8737318991),
        (7, 0, 0, 0, 6451836),
        (6, 1, 0, 0, 33076415),
        (5, 2, 0, 0, 1395267006),
        (4, 3, 0, 0, 2365424823),
        (4, 2, 1, 0, 958443163),
        (4, 2, 0, 1, 723077298),
        (3, 3, 1, 0, 4113040463),
    ],
}


def cubic(q):
    return 8*q**3-4*q**2-4*q+1


lo = Q(90096886790241912,10**17)
hi = lo+Q(1,10**17)
assert Q(9,10) < lo < hi < 1 and cubic(lo) < 0 < cubic(hi)
# cos(2*pi/7), cos(4*pi/7), cos(6*pi/7)
c1 = 2*hi**2-1
cos_upper = [1,c1,2*c1**2-1,-lo,-lo,2*c1**2-1,c1]
def multipliers(b,d):
    return [Q(1),b,d,Q(0),Q(0),d,b]


b_lo,b_hi = 2*lo-1,2*hi-1
lower = multipliers(b_lo,1-b_hi**2)
upper = multipliers(b_hi,1-b_lo**2)
scale = 10**14
# cosines rounded upward in units of 1/scale
cos_ceil = [-((-c*scale)//1) for c in cos_upper]


@lru_cache(None)
def moment(freq, counts):
    """Sum of upper cosines over all labeled assignments, and their count."""
    if not freq:
        assert sum(counts)==0
        return (1,0,0,0,0,0,0)
    hist = [0]*7
    for j,m in enumerate(counts):
        if not m:
            continue
        rest = list(counts)
        rest[j] -= 1
        shift = freq[-1]*(0,1,-1,2,-2)[j]
        for k,val in enumerate(moment(freq[:-1],tuple(rest))):
            hist[(k+shift)%7] += val
    return tuple(hist)


def character(freq, row):
    a,b,c,d,weight = row
    counts = (len(freq)-a-b-c-d,a,b,c,d)
    assert min(counts)>=0 and weight>0
    hist = moment(freq,counts)
    return Q(weight*sum(v*w for v,w in zip(hist,cos_ceil)),10**12*scale*sum(hist))


def run():
    rho = sum(x**8 for x in upper)
    assert rho < Q(10376,10000)**8
    T = 7*hi/(1+hi)
    assert T**8 < Q(319771,100000)**8*sum(x**8 for x in lower)
    assert T**16 < Q(325885,100000)**16*sum(x**8 for x in lower)
    # Arbitrary coefficients on triples, two sides of the matching split.
    assert (7*lo/(1+lo))**2 > 7
    assert 7**10*T**43 < Q(3088,1000)**63
    assert 7**73 < Q(3088,1000)**126
    for r in range(1,8):
        h = 8-r
        target = Q(10376,10000)**h-1
        count = 0
        slack = 0
        for freq in combinations_with_replacement(range(7),r):
            base = prod(upper[i] for i in freq)
            new = sum(lower[t]**h*prod(lower[(i+t)%7] for i in freq)
                      for t in (1,2,5,6))
            dual = sum(character(freq,row) for row in DUAL[r])
            residual = new-target*base-dual
            if not any(freq):
                slack = residual
            else:
                assert residual >= -Q(1,10**9), (freq,float(residual))
            count += 1
        assert slack > Q(7**r-1,10**9), (r,float(slack))
        print(r,count,'types, positive origin slack after errors')
        moment.cache_clear()


if __name__ == '__main__':
    run()
