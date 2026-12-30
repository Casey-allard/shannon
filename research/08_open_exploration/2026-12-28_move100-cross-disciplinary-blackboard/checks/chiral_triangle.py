"""Integer checks in Z[2 cos(2 pi/7)] and numerical entropy diagnostics."""
from itertools import product
from math import log
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Assertions required")
r = run_path(str(Path(__file__).with_name("melody.py")))
add, mul, scale, pos = (r[k] for k in ("add", "mul", "scale", "positive"))
zero, one, w = (0, 0, 0), (1, 0, 0), (0, 1, 0)
u = (-1, 0, 1)
assert mul(u, (-1, 1, 1)) == one
v = [one, u, zero, zero, zero, zero, u]
s = [zero, one, w, u, scale(u, -1), scale(w, -1), scale(one, -1)]
D = (-1, 2, 1)
assert add(scale(s[2], 2), scale(s[4], -1)) == D and pos(D)
L = add(one, scale(u, 2))
# b_j = B_j/L. Check normalized pure triple coefficient < 1/2.
B = [add(one, mul(u, x)) for x in r["cos2"]]
assert B[0] == L and B[3] == zero and all(map(pos, B[:3]))
assert pos(add(scale(mul(mul(D, D), mul((4, 0, -1), mul(mul(B[1], B[1]), B[2]))), 9),
               scale(L, -196)))


def f(x, y, z):
    # F multiplied by 3D/T
    vs = add(v[(x-y) % 7], v[(y-z) % 7], v[(z-x) % 7])
    return add(mul(D, vs), *(s[(x+y+z-3*j) % 7] for j in (x, y, z)))


R = range(7)
p = {}
for x, y in product(R, repeat=2):
    line = [f(x, y, z) for z in R]
    total = add(*line)
    assert total == mul(D, add(scale(v[(x-y) % 7], 7), scale(L, 2)))
    assert pos(add(scale(mul(D, L), 21), scale(mul(total, L), -1)))
    for z, a in enumerate(line):
        assert a == zero or pos(a)
        slack = add(total, scale(mul(L, a), -1))
        assert slack == zero or pos(slack)
        if (y-x) % 7 == 2:
            assert a == scale(mul(D, v[(z-x) % 7]), 2)
        p[x, y, z] = a
assert f(0, 0, 5) == zero and pos(f(0, 0, 2))
assert add(*p.values()) == scale(mul(D, L), 147)
print("Exact signs, Fourier margin, all conditionals and oriented edge rule passed")


def val(x):
    return sum(v*(r["lo"]/r["den"])**i for i, v in enumerate(x))


def entropy(weights):
    a = [val(x) for x in weights if x != zero]
    b = sum(a)
    return sum(x/b*log(b/x) for x in a)


pair = entropy([add(*(p[x, y, z] for z in R)) for x, y in product(R, repeat=2)])
triple = entropy(p.values())
print("Numerical support and entropies", sum(x != zero for x in p.values()), pair, triple)
print("Nats per site for neighbors and simultaneous completions",
      pair-log(7)-log(val(L)), triple-pair-log(val(L)))
