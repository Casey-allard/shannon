"""Verify the mixed square under arbitrary time-dependent switching."""
from itertools import product
from functools import lru_cache
from fractions import Fraction as F

if not __debug__:
    raise ValueError("Assertions required")

V = [tuple(map(int,x)) for x in
     "03 11 24 32 40 60 30 51 26 52 16 53 05 44 45 65 56".split()]
ops = list(product(range(2),(1,-1),range(7)))
dihedral = [(0,)+tuple(1+(s*j+r)%7 for j in range(7))
            for s,r in product((1,-1),range(7))]
states = [(1,)+tuple(int((j+r)%7 in (0,2,4)) for j in range(7))
          for r in range(7)] + [(2,)+(1,)*7]


def perm(v,p):
    return tuple(v[i] for i in p)


def canonical(v):
    return max(perm(v,p) for p in dihedral)


def forward(w,op):
    axis,sign,r=op
    x=[sum(w[1:])]+[0]*7
    for i,p in enumerate(V):
        x[1+(sign*p[axis]+r)%7]+=w[0 if i<4 else 1+(i-4)//2]
    return x


def back(op,v):
    axis,sign,r=op
    x=[0]+[v[0]]*7
    for i,p in enumerate(V):
        x[0 if i<4 else 1+(i-4)//2]+=v[1+(sign*p[axis]+r)%7]
    return tuple(x)


def polynomial(x):
    return x**4-x**3-6*x*x-3*x+1


lo,hi=F("3.16424793"),F("3.16424794")
assert polynomial(lo)<0<polynomial(hi)
# Derivative is positive on [3,4] by expansion at 3.
# Store coefficients of 1,R,R^2,R^3, reduced by the quartic.
def times_r(v):
    a,b,c,d=v
    return (-d,a+3*d,b+6*d,c+d)


def plus(v,w):
    return tuple(x+y for x,y in zip(v,w))


def nonnegative(v):
    return sum(x*(lo if x>=0 else hi)**j for j,x in enumerate(v))>=0


# Scale the Perron column by R(R+2). Encode nonnegative linear
# combinations of the four types in separate, carry-free digits.
basis = [(0,2,1,0),(0,-3,-1,1),(0,1,1,0),(-1,0,1,0)]
units = [1<<(32*j) for j in range(4)]
v = tuple(units[j] for j in (0,1,2,2,2,2,1,3))


@lru_cache(None)
def decode(z):
    counts=[(z>>(32*i))%(1<<32) for i in range(4)]
    return tuple(sum(t*c[j] for t,c in zip(counts,basis)) for j in range(4))


def pair(z,w):
    return sum(a*b for a,b in zip(z,w))


@lru_cache(None)
def dominates(target,z):
    return nonnegative(plus(target,tuple(-x for x in decode(z))))


def verify():
    for w,op in product(states,ops):
        x=forward(w,op)
        assert sum(x[1:])>=3*x[0]
        assert all(x[1+i]+x[1+(i+1)%7]<=x[0] for i in range(7))
        assert pair(x,v)==pair(w,back(op,v))
    assert all(nonnegative(a) for a in basis)
    assert all(decode(y)==times_r(decode(x))
               for x,y in zip(v,back((0,1,0),v)))
    base={tuple(decode(pair(perm(v,p),w)) for w in states) for p in dihedral}
    current={v}
    for d in range(1,9):
        # Row sum at most 4, largest generator has sum 9.
        assert 9*4**d < 2**32
        base={tuple(times_r(a) for a in q) for q in base}
        images={canonical(back(op,z)) for op in ops for z in current}
        current=set()
        for z in images:
            vals=tuple(pair(z,w) for w in states)
            if not any(all(dominates(a,b) for a,b in zip(q,vals)) for q in base):
                current.add(z)
        print("depth, images, pending",d,len(images),len(current),flush=True)
        if not current:
            break
    assert not current
    print("switching certified")


if __name__=="__main__":
    verify()
