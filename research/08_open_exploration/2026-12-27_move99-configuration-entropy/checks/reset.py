"""Exact finite controls for the two conditional laws and the G13 example."""
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O")


def add(*terms):
    return tuple(map(sum, zip(*terms, strict=True)))


def multiply(a, b):
    # u=1/(2 cos(pi/q)), u^2=1-u for q=5 and u^3=2u^2+u-1 for q=7.
    n = len(a)
    out = [0]*(2*n-1)
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            out[j+k] += x*y
    for j in range(2*n-2, n-1, -1):
        for i, x in enumerate((1, -1) if n == 2 else (-1, 1, 2)):
            out[j-n+i] += out[j]*x
    return tuple(out[:n])


def gap(i, j, q):
    return min((i-j) % q, (j-i) % q)


def check(q):
    n = (q-1)//2
    zero = (0,)*n
    one = (1,)+(0,)*(n-1)
    u = (0, 1)+(0,)*(n-2)
    r = [one, zero, u] if q == 5 else [one, zero, (0, 2, -1), (-1, 3, -1)]
    row = [r[gap(0, j, q)] for j in range(q)]
    for j, x in enumerate(row):
        assert add(x, multiply(u, add(row[j-1], row[(j+1) % q]))) == one
    assert multiply(add(*row), add(one, u, u)) == (q,)+(0,)*(n-1)
    assert add(one, multiply(u, u), multiply(u, u),
               multiply(multiply(u, u), add(r[2], r[2]))) == add(one, u, u)
    if q == 7:
        return
    square = [(i, 2*i % 5) for i in range(5)]
    keyed = [x+((j+x[0]**2) % 5, 2*j % 5) for x in square for j in range(5)]
    for code in (square, keyed):
        for x in code:
            for axis in range(len(x)):
                h = [zero]*q
                for y in code:
                    d = [gap(i, j, q) for i, j in zip(x, y, strict=True)]
                    assert x == y or 2 in d
                    weight = one
                    for j, dist in enumerate(d):
                        if j != axis:
                            weight = multiply(weight, (one, u, zero)[dist])
                    h[y[axis]] = add(h[y[axis]], weight)
                assert h == [row[(j-x[axis]) % q] for j in range(q)]


for size in (5, 7):
    check(size)
print("PASS: P R, complementary row sums, Q pairing and all pentagon slice rows")

# First prime over 36. Construct the perpendicular lines sparsely.
p = 37
points = [(1, a, b) for a, b in product(range(p), repeat=2)]
points += [(0, 1, a) for a in range(p)] + [(0, 0, 1)]
assert len(points) == p*p+p+1
lines = [{j for j, (x, y, z) in enumerate(points) if (a*x+b*y+c*z) % p == 0}
         for a, b, c in points]
for i, line in enumerate(lines):
    assert len(line) == p+1 and all(i in lines[j] for j in line)
    assert all(len(line & lines[j]) == 1 for j in range(i))
print("PASS: sparse PG(2,37) orthogonality, degrees and pair intersections")
