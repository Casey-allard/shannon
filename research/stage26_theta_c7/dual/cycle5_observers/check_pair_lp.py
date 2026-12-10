"""Exact rational replay of the dimension-independent two-point LP certificate at 9/16."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

A = F(9,16)
P = (F(1), F(0), F(27,34), F(6,17), F(6,17), F(27,34), F(0))
M = sum(P)
K = (F(1), A, F(0), F(0), F(0), F(0), A)
DELTA = (F(1),) + (F(0),)*6


def verify_base():
    # c=cos(pi/7) is the root above sqrt(3)/2 of the minimal cubic.
    # The cubic is increasing on [sqrt(3)/2,1], since its derivative is
    # positive there. The bounds below use rational arithmetic throughout.
    def cubic(x): return 8*x**3-4*x**2-4*x+1
    lower,upper=F(9,10),F(901,1000)
    assert lower**2 > F(3,4) and cubic(lower)<0<cubic(upper)
    alpha_upper,beta_lower=F(9,40),F(31,50)
    assert 4*upper**3-3*upper<alpha_upper  # cos(3pi/7)
    assert 2*lower**2-1==beta_lower       # cos(2pi/7)
    u,v=P[2],P[3]
    bounds=(1-2*u*alpha_upper-2*v*upper,
            1-2*u*upper+2*v*beta_lower,
            1+2*u*beta_lower-2*v*alpha_upper)
    assert min(bounds)>0
    assert M==F(56,17) and M*sum(K)==7
    residual=tuple(sum(K[(y-x)%7]*(P[x]-DELTA[x]) for x in range(7)) for y in range(7))
    assert residual==(0,F(243,544),F(135,136),F(543,544),F(543,544),F(135,136),F(243,544))
    factor=F(243,238)
    assert all(r<=factor*(1-k) for r,k in zip(residual,K,strict=True))
    return residual,factor


def transform(law):
    # Compute unnormalized Fourier values in Q[z]/(1+z+...+z^6).
    values={}
    for k in law:
        coefficients=[F(0)]*7
        for x,weight in law.items():
            phase=sum(a*b for a,b in zip(k,x,strict=True))%7
            coefficients[phase]+=weight
        values[k]=tuple(c-coefficients[6] for c in coefficients[:6])
    return values


def main():
    residual,factor=verify_base()
    mix=1/factor
    assert mix==F(238,243)
    previous={():F(1)}
    last_load={():F(1)}
    last_fourier=transform(previous)
    base_fourier=transform({(x,):p for x,p in enumerate(P)})
    for n in (1,2,3):
        points=list(product(range(7),repeat=n))
        origin=(0,)*n
        law={x:(previous[x[1:]] if x[0]==0 else P[x[0]]*(M/7)**(n-1)) for x in points}
        assert law[origin]==1 and sum(law.values())==M**n
        assert min(law.values())>=0 and max(law.values())<=1
        assert all(law[x]==0 for x in product((0,1,6),repeat=n) if x!=origin)
        actual_fourier=transform(law)
        for k in points:
            if any(k[1:]): wanted=last_fourier[k[1:]]
            else: wanted=tuple(M**(n-1)*v for v in base_fourier[(k[0],)])
            assert actual_fourier[k]==wanted
        # Sum every nonzero kernel term directly. The comparison checks the
        # recurrence and the stronger, offset-specific telescoping inequality.
        readings=defaultdict(F)
        for d in product((-1,0,1),repeat=n):
            weight=A**sum(v!=0 for v in d)
            for x,px in law.items():
                y=tuple((a+b)%7 for a,b in zip(x,d,strict=True))
                readings[y]+=weight*px
        for y in points:
            assert readings[y]==K[y[0]]*last_load[y[1:]]+residual[y[0]]
            kernel=F(1)
            for coordinate in y: kernel*=K[coordinate]
            assert readings[y]<=kernel+factor*(1-kernel)
            assert (1-mix)*kernel+mix*readings[y]<=1
        assert (1-mix)+mix*sum(law.values())==1+F(238,243)*(M**n-1)
        previous,last_fourier,last_load=law,actual_fourier,readings
    print('Exact base signs and telescoping bound verified. All Fourier values, shifted loads and objectives agree in dimensions 1, 2 and 3.')


if __name__=='__main__':
    main()
