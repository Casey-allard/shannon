"""Exact reversible-routing obstruction on two true cube optimizers and a strict toy gap."""
from hashlib import sha256
from itertools import combinations, permutations, product
from fractions import Fraction
from check import DUAL, bijections, mask, vertices, confusable


def loop_permutations(bags):
    states = {tuple(range(10))}
    for i,b in enumerate(bags):
        layer = bijections(b,bags[(i+1)%7])
        states = {tuple(move[x] for x in p) for p in states for move in layer}
    return states


def raw_bags(rows, axis):
    slices = [set() for _ in range(7)]
    for i,b in enumerate(rows):
        for p in vertices(b):
            w = (i,*divmod(p,7))
            slices[w[axis]].add(w[:axis] + w[axis+1:])
    return [mask(s|slices[(i+1)%7]) for i,s in enumerate(slices)]


def possible_reversible_support(states):
    while states:
        edges = {(i,j) for perm in states for i,j in enumerate(perm)}
        new = {perm for perm in states if all((j,i) in edges for i,j in enumerate(perm))}
        if new == states:
            return states
        states = new
    return states


def check_toy():
    ids = (0,1,2)
    cycle = (1,2,0)
    swap = (1,0,2)
    layers = [[ids,cycle],[ids,cycle],[swap],[ids],[ids],[ids],[ids]]
    states = {ids}
    for layer in layers:
        edges = set().union(*(set(enumerate(p)) for p in layer))
        assert set(layer) == {p for p in permutations(ids) if set(enumerate(p)) <= edges}
        states = {tuple(q[x] for x in p) for p in states for q in layer}
    assert len(states) == 3
    cuts = list(product((-1,1),repeat=3))
    def cost(p,c):
        return sum(c[i] == c[j] for i,j in enumerate(p))
    assert max(min(cost(p,c) for c in cuts) for p in states) == 1
    assert min(Fraction(sum(cost(p,c) for p in states),3) for c in cuts) == Fraction(5,3)


def multiply(a,b):
    return [[sum(x*y for x,y in zip(row,column,strict=True)) for column in zip(*b)] for row in a]


def positive_definite(a):
    # Fraction-free symmetric elimination. Pivots are leading principal minors.
    a = [row.copy() for row in a]
    den = 1
    for k in range(len(a)):
        pivot = a[k][k]
        assert pivot > 0
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):
                new = pivot*a[i][j] - a[k][i]*a[k][j]
                q,r = divmod(new,den)
                assert r == 0
                a[i][j] = q
        den = pivot


def product_spectrum(counts, norm, beta):
    mult = sum(counts[0])
    assert all(sum(row) == mult for row in counts) and all(sum(col) == mult for col in zip(*counts))
    den = 10*mult
    d = [[10*z-mult for z in row] for row in counts]
    gram = multiply(list(zip(*d)),d)
    positive_definite([[int(i==j)*(norm.numerator*den)**2-norm.denominator**2*gram[i][j]
                        for j in range(10)] for i in range(10)])
    assert norm**3 < beta
    for m,g in [(d,den), ([[d[i//10][j//10]*d[i%10][j%10] for j in range(100)]
                              for i in range(100)],den**2)]:
        positive_definite([[int(i==j)*2*beta.numerator*g+beta.denominator*(m[i][j]+m[j][i])
                            for j in range(len(m))] for i in range(len(m))])


def matrices(perms):
    p = [[0]*10 for _ in range(10)]
    for move in perms:
        for i,j in enumerate(move):
            p[i][j] += 1
    return p


def check_full_atlas():
    bags = [11000487674024,46184859698464,175961591324674,140781514203146,88004956259648,18727298958369,5773140754600]
    for b in bags:
        assert b.bit_count() == 10 and all(not confusable(i,j) for i,j in combinations(vertices(b),2))
    pack = [max(p.bit_count() for p in range(128) if not (p & ((p<<1 | p>>6)&127))
                and not ((p | ((p<<1 | p>>6)&127)) & ~j)) for j in range(128)]
    assert sum(pack[sum(((b>>x)&1)<<i for i,b in enumerate(bags))] for x in range(49)) == 28
    counts = [[int(i==j) for j in range(10)] for i in range(10)]
    for i,b in enumerate(bags):
        counts = multiply(counts,matrices(bijections(b,bags[(i+1)%7])))
    product_spectrum(counts,Fraction(5,8),Fraction(1,4))


def main():
    check_toy()
    check_full_atlas()
    path = DUAL.parents[2]/'search/upper/c7_cube_33_orbits.txt'
    assert sha256(path.read_bytes()).hexdigest() == 'af0c5cfa17b55df395b761a67ec72402c818bb4c5333c08ad6919500a29fc912'
    orbits = {int(f[0]): [int(w,16) for w in f[3:]] for line in path.read_text().splitlines()
              if line and not line.startswith('#') for f in [line.split()]}
    for axis in range(3):
        bags = raw_bags(orbits[0],axis)
        for s in range(7):
            assert not possible_reversible_support(loop_permutations(bags[s:]+bags[:s]))
    states = loop_permutations(raw_bags(orbits[88],1))
    assert len(states) == 3208 and len(possible_reversible_support(states)) == 1724
    product_spectrum(matrices(states),Fraction(79,100),Fraction(1,2))
    upper = [0,1,0,1,1,0,0,-1,1,-1,0,-1,1,1,0,1,1,1,0,0,0,-1,0,0,-1,1,-1,0,1,1,0,0,1,0,0,0,1,0,0,0,0,0,1,1,0]
    W = [[0]*10 for _ in range(10)]
    for (i,j),z in zip(combinations(range(10),2),upper,strict=True):
        W[i][j],W[j][i] = z,-z
    vals = [sum(W[i][j] for i,j in enumerate(p)) for p in states]
    assert min(vals) == 6
    print('strict mixed cost 5/3 versus deterministic 1; orbit 0 empty reversible support on 21 roots; orbit 88: 3208 loops, min antisymmetric witness 6; tensor spectra above -1/2 (optimal raw) and -1/4 (full lift 28)')


if __name__ == '__main__':
    main()
