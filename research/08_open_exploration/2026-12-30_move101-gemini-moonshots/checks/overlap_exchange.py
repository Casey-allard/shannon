"""Small exact checks for OVERLAP_EXCHANGE.md."""
from fractions import Fraction as Q
from itertools import product, combinations, permutations
from reattach import far


def algebra():
    # Check the linear identities on a basis in (a,d,e,u,AD,AE,CD,CE).
    v = ((1,0,0), (2,1,0), (4,4,1))
    for r in range(8):
        a,d,e,u,b,c,f,g = (Q(i == r) for i in range(8))
        s, x, y = d+e, b+c, f+g
        m = 4*a+2*s+u
        h = ((a,d,a+d-b), (e,u,u+e-g), (a+e-c,u+d-f,0))
        def compare(i):
            return sum((v[i][j]*v[2][k]+v[2][j]*v[i][k])*h[j][k]
                       for j,k in product(range(3), repeat=2))
        short = 2*m-compare(0)
        long = Q('6.636')*m-compare(1)
        assert short == x-m/2+Q('2.5')*u
        assert long == 2*x+y-Q('.864')*m+10*a-Q('2.5')*u
        assert long+Q('1.2')*short+s-y == Q('3.2')*(x-Q('.30125')*m+Q('2.5')*a)
        assert long+Q('.6')*short == Q('2.6')*(x-a)+y-u-Q('1.164')*m+Q('12.6')*a
    m = Q('3.317')**2
    assert Q('.30125')*m/Q('4.5') > Q('.7365555')
    assert Q('1.164')*m-Q('12.6') == Q('.206897196') > Q('3.6')*Q('.05747')


def hall():
    # Enumerate all pairs of separated subsets of C7. Compare brute-force
    # replacement against all injections, including the empty map.
    sets = [set(t) for n in range(4) for t in combinations(range(7), n)
            if all(far((i,), (j,)) for i,j in combinations(t, 2))]
    strict = 0
    for t, a in product(sets, repeat=2):
        optimal = max(len(b) for b in sets if b <= a | t) == len(a)
        injection = any(all(not far((i,), (j,)) for i,j in zip(t,p))
                        for p in permutations(a,len(t)))
        assert optimal == injection
        strict += optimal and bool(t-a)
    assert strict
    return len(sets)**2, strict


def reflect(w, i, k):
    return ((6-w[0] if i else w[0]),) + w[1:-1] + ((6-w[-1] if k else w[-1]),)


def markers():
    base = {(3,0), (3,2)}
    full = base | {(0,4)}
    def join(left, right):
        return {x+y[::-1] for x,y in product(left,right)}
    a,d,e,c = (join(l,r) for l,r in product((base,full), repeat=2))
    total = 0
    for i,k in product(range(2), repeat=2):
        b = {reflect(w,0,k) for w in d}
        h = {reflect(w,i,0) for w in e}
        z = {reflect(w,i,k) for w in c}
        assert a == b & h and b | h <= z
        assert all(far(x,y) for x,y in combinations(z,2))
        total += len(a & b & h & z)
    assert total == 4*len(a) == sum(
        reflect(w,0,k) in d and reflect(w,i,0) in e and reflect(w,i,k) in c
        for w,i,k in product(a, range(2), range(2)))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    algebra()
    markers()
    pairs, strict = hall()
    print(f'PASS exact coefficients, four orientations, {pairs} pairs, {strict} require distinct edges')
