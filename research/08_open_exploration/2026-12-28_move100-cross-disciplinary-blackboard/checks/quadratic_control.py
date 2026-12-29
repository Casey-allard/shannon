"""Verify the quadratic control for the inference from B131 to density."""
if not __debug__:
    raise RuntimeError("Assertions required")


def dot(x,y):
    return (x & y).bit_count() % 2


def q(x):
    return dot(x >> 4, x & 15)


def rank(rows):
    basis = {}
    for x in rows:
        while x:
            i = x.bit_length()
            if i not in basis:
                basis[i] = x
                break
            x ^= basis[i]
    return len(basis)


V = range(256)
J = [x for x in V if q(x) == 0]
assert len(J) == 136
for y in V:
    assert sum((-1)**dot(x,y) for x in J) == 128*(y == 0)+8*(-1)**q(y)
    assert sum((9 if x == 0 else 1)*(-1)**dot(x,y) for x in J) >= 0
assert rank(sum((1-q(x^y)) << y for y in V) for x in V) == 10
assert rank(sum((q(x^y)^q(x)^q(y)) << y for y in V) for x in V) == 8
assert (9+135) == 16*9 and 10 < 16
print("Quadratic control: theta 16, binary fitting rank 10, polar rank 8")
