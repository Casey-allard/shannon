"""Replay the two-anchor handle certificates and the exception-free theta-prime face."""
from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
ZERO = (0,0,0)
ONE = (1,0,0)
A = (0,1,0)
# a^3=2a^2+a−1; a=(2cos(pi/7))^−1. Triples are coefficients of 1,a,a^2.
POWERS = [ONE,A,(0,0,1),(-1,1,2),(-2,1,5)]
COSINES = [(2,0,0),(1,1,-1),(-1,1,0),(-1,-2,1)]


def add(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


def scale(k,a):
    return tuple(k*x for x in a)


def mul(a,b):
    return tuple(sum(x*y*POWERS[i+j][h] for i,x in enumerate(a) for j,y in enumerate(b))
                 for h in range(3))


def root_interval():
    lo,hi=Q(1,2),Q(3,5)
    def f(t):
        return 1-t-2*t*t+t**3
    assert f(lo)>0>f(hi)
    for _ in range(224):
        m=(lo+hi)/2
        if f(m)>0:
            lo=m
        else:
            hi=m
    return lo,hi


LO,HI=root_interval()


def lower(a):
    return sum(min(x*LO**i,x*HI**i) for i,x in enumerate(a))


def positive(a):
    assert lower(a)>0


def nonnegative(a):
    if a!=ZERO:
        positive(a)


def triple(row):
    return tuple(Q(x,row[-1]) for x in row[1:4])


def core_orbit(x,t):
    p = (q for q in permutations(range(len(x))) if tuple(t[i] for i in q)==t)
    direct = [tuple(x[i] for i in q) for q in p]
    return min(direct + [tuple((u-v)%7 for u,v in zip(t,y,strict=True)) for y in direct])


def core_test(cert):
    t=tuple(cert['delta'])
    n=len(t)
    D=list(product((-1,0,1),repeat=n))
    orbit_values={tuple(row[0]):triple(row) for row in cert['weights']}
    assert len(orbit_values)==len(cert['weights'])
    for rep,p in orbit_values.items():
        assert core_orbit(rep,t)==rep
        positive(p)
    orbit_values[(0,)*n]=ONE  # anchor interchange then puts unit mass at t as well
    weight={x:orbit_values.get(core_orbit(x,t),ZERO) for x in product(range(7),repeat=n)}
    assert weight[(0,)*n]==weight[t]==ONE
    for x in weight:
        total=ZERO
        for z in D:
            y=tuple((v+d)%7 for v,d in zip(x,z,strict=True))
            total=add(total,mul(POWERS[sum(v!=0 for v in z)],weight[y]))
        assert total==ONE


def spectrum(frequency):
    # Coefficient at (i,j,k) sums the character over physical differences with
    # i distance-one, j distance-two and k distance-three entries.
    table={(0,0,0):ONE}
    for f in frequency:
        nxt=table.copy()
        for k in range(3):
            j=f*(k+1)%7
            cos_pair=COSINES[min(j,7-j)]
            for shape,coefficient in table.items():
                new=list(shape);new[k]+=1;new=tuple(new)
                nxt[new]=add(nxt.get(new,ZERO),mul(coefficient,cos_pair))
        table=nxt
    return table


def complement_test(cert):
    n=cert['n']
    total=spectrum([0]*n)  # frequency zero is given mass one before dividing by (1+2a)^n
    seen=set()
    for row in cert['weights']:
        frequency=tuple(map(int,row[0]))
        assert len(frequency)==n and list(frequency)==sorted(frequency) and 3 in frequency
        assert frequency not in seen
        seen.add(frequency)
        w=triple(row);positive(w)
        for shape,val in spectrum(frequency).items():
            total[shape]=add(total[shape],mul(w,val))
    norm=ONE
    for _ in range(n):
        norm=mul(norm,(1,2,0))
    assert total[(0,0,0)]==norm
    for i in range(1,n+1):
        assert total[(i,0,0)]==ZERO
    for shape in ((0,1,0),(0,0,1),(1,0,1)):
        assert total[shape]==ZERO
    for val in total.values():
        nonnegative(val)


def exception_test():
    theta_lo=7/(1+2*HI);theta_hi=7/(1+2*LO)
    assert 2+2/(1+LO)<theta_lo-Q(3,100)
    assert 3<theta_lo-Q(3,100)
    raw={5:561192,12:561192,15:1000003,20:413586,24:413586,25:745254,27:745254,
         29:561192,30:561192,33:81919,35:413586,39:745254,41:745254,44:1000003,46:413586}
    p={divmod(i,7):Q(v,10**6) for i,v in raw.items()}
    def entry(x,y):
        distance=[(i-j)%7 for i,j in zip(x,y,strict=True)]
        return POWERS[sum(d!=0 for d in distance)] if all(d in (0,1,6) for d in distance) else ZERO
    tail=[x for x in product(range(7),repeat=2) if entry(x,(0,0))==entry(x,(1,3))==ZERO]
    assert len(tail)==31 and set(p)<=set(tail)
    norm=ZERO
    for x in tail:
        response=ZERO
        for y,w in p.items():
            response=add(response,scale(w,entry(x,y)))
        nonnegative(add(response,(-1,0,0)))
        norm=add(norm,scale(p.get(x,0),response))
    assert 2-lower(scale(-1,norm))<theta_lo**2-Q(3,100)
    assert theta_lo**14>19573094 and theta_hi**14<19573094+Q(3,100)


if __name__=='__main__':
    small=json.loads((HERE/'pair_certificates.json').read_text())
    assert [c['delta'] for c in small]==[[1,2],[2,2],[2,3],[3,3],[1,1,3]]
    for cert in small:
        core_test(cert)
    packet=json.loads((HERE/'exception_free_certificates.json').read_text())
    assert [c['n'] for c in packet]==[4,5,6,7]
    for cert in packet:
        complement_test(cert)
    exception_test()
    print('Five exact two-anchor completions; three exceptional shapes gain at least 3/100. Native theta-prime equals theta^n on the exception-free graph for all n>=4. Dimension-14 exceptional branch <= 19573093.')
