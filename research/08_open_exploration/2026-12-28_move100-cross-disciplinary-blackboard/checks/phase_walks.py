"""Exact controls for phase lifting, including all binary note sets."""
from itertools import combinations, product


def gap(x, y, p):
    return min((x-y) % p, (y-x) % p)


def check():
    # Coordinates in 1,z,...,z^5 with z^6=-1-z-...-z^5.
    sets = list(product(range(2), repeat=7))
    values = [tuple(v-b[6] for v in b[:6]) for b in sets]
    assert len(set(values)) == 127 and values[0] == values[-1]
    for m in (1, 2, 3, 4, 5, 8):
        p, q = 7*m+3, 2*m+1
        for x, y in product(range(p), repeat=2):
            a, r = divmod(7*x, p)
            b, s = divmod(7*y, p)
            assert r % 7 == 4*a % 7
            d = (b-a) % 7
            assert (gap(x, y, p) >= q) == (
                d in (3, 4) or (d == 2 and s > r) or (d == 5 and r > s))
    fine = [(x, 3*x % 10) for x in range(10)]
    coarse = [tuple(7*t//10 for t in v) for v in fine]
    for words, p, q in ((fine, 10, 3), (coarse, 7, 2)):
        assert all(max(gap(a,b,p) for a,b in zip(x,y)) >= q
                   for x,y in combinations(words,2))
    ring = [(2*i % 7, i) for i in range(7)]
    assert all(max(gap(a,b,7) for a,b in zip(x,y)) >= 2
               for x,y in combinations(ring,2))
    for x,y in zip(ring,ring[1:]+ring[:1]):
        assert (y[0]-x[0]) % 7 == 2 and gap(x[1],y[1],7) == 1
    code = {(2*a % 7, (a+2*b) % 7, (a+b) % 7, b)
            for a,b in product(range(7), repeat=2)}
    assert len(code) == 49 and all(max(gap(x,0,7) for x in v) >= 2
                                   for v in code if any(v))
    for i,v in enumerate(((2,1,1,0),(0,2,1,1),(-1,1,2,-1),(1,1,-1,2))):
        assert tuple(x % 7 for x in v) in code and v[i] == 2
        assert all(abs(x) <= 1 for j,x in enumerate(v) if j != i)
    print("127 harmonic values, local lifts, ten-word projection and forced ring verified")


if __name__ == "__main__":
    check()
