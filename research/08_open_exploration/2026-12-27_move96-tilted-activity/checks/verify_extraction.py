"""Independently evaluate returned guarantees in Z[z]/(z^7-1), z a 7th root."""
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from extract import extract

ONE = (1,0,0,0,0,0,0)


def times(x,y):
    out = [0]*7
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            out[(i+j)%7] += a*b
    return tuple(out)


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def scale(x,t):
    return tuple(a*t for a in x)


def cosine(j):
    return tuple(int(i==j%7)+int(i==(-j)%7) for i in range(7))


def compare(poly, field_element):
    a,b,c = field_element
    x = cosine(1)
    actual = add(add(scale(ONE,a),scale(x,b)),scale(times(x,x),c))
    assert len({u-v for u,v in zip(poly,actual)}) == 1


def adjacent(x,y):
    return all(abs(a-b) in (0,1,6) for a,b in zip(x,y))


def check(weights,shift):
    result = extract(weights,shift)
    code = result['code']
    assert set(code) <= set(weights) and len(code)==len(set(code))
    assert all(not adjacent(x,y) for x,y in combinations(code,2))
    # Independent root-of-unity evaluation, including both orientations.
    top = bottom = (0,)*7
    for x,m in weights.items():
        for y,n in weights.items():
            term = scale(ONE,m*n)
            for i,j in zip(x,y):
                term = times(term,add(scale(ONE,shift**2),cosine(3*(i-j))))
            top = add(top,term)
            if adjacent(x,y):
                bottom = add(bottom,term)
    compare(top,result['numerator'])
    compare(bottom,result['denominator'])
    # Direct formal check of the cardinality inequality by rational isolation
    # of x = 2 cos(2 pi/7), independent of the sign method in extract.py.
    coeff = [len(code)*a-b for a,b in zip(bottom,top)]
    assert coeff[1:4] == coeff[6:3:-1]
    if len(set(coeff)) == 1:
        return
    a = coeff[0]-2*coeff[2]+coeff[3]
    b = coeff[1]-coeff[3]
    c = coeff[2]-coeff[3]
    # 2cos(6pi/7)=1-x-x^2. Use shrinking dyadic intervals.
    h,k = 1,1
    while True:
        v = a*k*k+b*h*k+c*h*h
        err = abs(b)*k+abs(c)*(2*h+1)
        if abs(v)>err:
            assert v>0
            break
        h,k = 2*h+1,2*k
        if h**3+h*h*k-2*h*k*k-k**3 > 0:
            h -= 1


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    for mask in range(1,128):
        check({(i,):i+1 for i in range(7) if mask & (1<<i)},3)
    check({p:1 for p in product(range(7),repeat=2)},4)
    check({(i,j,(i+5*j)%7):1 for i,j in product(range(7),repeat=2)},5)
    check({(i,(2*i)%7):10**22+i for i in range(7)},31)
    for invalid in ({}, {(0,):0}, {(0,):1,(0,1):1}, {(7,):1}):
        try:
            extract(invalid)
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")
    print("PASS: 127 weighted supports, full square, plane, large weights and invalid inputs")
