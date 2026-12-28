"""JOINT product obstruction and S2 constants. Exact integers or intervals."""
from itertools import combinations, product

from fibers import joint
from history import D, I, dist, u

words = [tuple(map(int, x)) for x in joint]
indices = range(len(words))
boxes = {v: {i for i, x in enumerate(words)
             if all((a-b) % 7 < 2 for a, b in zip(x, v))} for v in product(range(7), repeat=2)}


def norm(row):
    return max(sum(row[i] for i in box) for box in boxes.values())


w = [8,0,8,0,0,9,9,9,11,7,2,7,8,2,6,7,7,0,7,12,12,13,0,8,8,0,12,0,12,0,20]
splits = [
    [7,0,7,0,0,0,0,0,4,0,2,1,2,0,5,5,5,0,5,0,0,1,0,7,7,0,0,0,0,0,1],
    [0,0,1,0,0,9,7,2,0,2,2,0,1,0,0,5,2,0,2,12,3,2,0,6,3,0,2,0,5,0,7],
]
v = [1,0,1,0,0,1,1,1,1,1,0,1,1,0,1,0,1,0,1,1,1,1,0,1,1,0,1,0,1,0,2]
assert len(w) == len(v) == len(words) == 31
assert min(v) >= 0 and sum(v) == 21 and norm(v) == 2
assert sum(w) == 204 and norm(w) == 20
for j, split in enumerate(splits):
    assert len(split) == len(w)
    pieces = [[0]*len(w) for _ in range(7)]
    for i, x in enumerate(words):
        assert 0 <= split[i] <= w[i]
        pieces[x[j]][i] = split[i]
        pieces[(x[j]-1) % 7][i] = w[i]-split[i]
    assert sum(map(norm, pieces)) <= 64
assert 204*20 <= 64**2
assert 16*50**4 < 15*51**4
assert 3*16*5 == 15*16 and 10*16*5**2 >= 15*16**2 and 33*5**3 >= 16**3
left = set(indices)
for corner in "46 55 04 61 21 16 35".split():
    left -= boxes[tuple(map(int, corner))]
assert {joint[i] for i in left} == set("03 12 23 34 43 53 63 64".split())
assert all(dist(words[i][0], words[j][0]) > 1 or dist(words[i][1], words[j][1]) <= 1
           for i, j in combinations(left, 2))
print("Two edge splittings and seven boxes with a puncturable remainder verified")

# Order the confusable edges lexicographically.
edges = [(i, j) for i, j in combinations(indices, 2)
         if all(dist(a, b) <= 1 for a, b in zip(words[i], words[j]))]
off = [
    1306,477,459,1330,856,749,579,1157,1492,409,543,809,315,642,1205,487,
    1228,1250,985,325,813,549,911,867,0,1013,1173,1547,1656,242,1547,256,
    972,1563,326,636,636,1351,2033,780,1351,293,281,1730,1376,376,790,0,
    0,1633,364,281,674,872,674,1497,2033,715,543,1497,1128,1370,1333,895,
    1189,715,0,954,777,1017,778,639,1040,545,1082,982,1055,1035,1063,
]
assert len(edges) == len(off) == 79
a = [[2036*(i == j)-200 for j in indices] for i in indices]
for (i, j), value in zip(edges, off):
    a[i][j] = a[j][i] = value-200
# Fraction-free elimination computes the leading minors.
prev = 1
for k in indices:
    pivot = a[k][k]
    assert pivot > 0
    for i in range(k+1, len(words)):
        for j in range(k+1, len(words)):
            a[i][j], rem = divmod(a[i][j]*pivot-a[i][k]*a[k][j], prev)
            assert rem == 0
    prev = pivot
print("Separated root at most 2036/200 on the 31-letter alphabet")

# s is cos(pi/7). The cubic bracket for u=1/(2s) is checked in history.
s = 1/(2*u)
g2 = -(2*s*s-1)/s
g3 = (4*s*s*s-3*s)/s
assert D("-.693") < g2.l < g2.u < 0 < g3.l < g3.u < D(".248")
assert (1/(1-g2)).l > D(".591009")
assert (1-7/(2*(1+s))).l > -1
alpha = s/(1+s)
assert (alpha*alpha*(3+2*(g2*g2+g3*g3))).u < D(".917")
print("S2 Fourier, pair and signed conditioning margins verified")

# Four cross edges for the square of the ordered-pair observable.
g = [I(1), I(1), g2, g3, g3, g2, I(1)]


def cycle_ratio(v):
    total = I(0)
    for i, j, z in product(range(7), repeat=3):
        total += v[i]*v[j]*g[z]*g[(z+i)%7]*g[(z+j)%7]*g[(z+i+j)%7]
    return total/(49*sum(t*t for t in v))


pin = [0,0,1,-1,-1,1,0]
negative = [0,1,1,0,0,1,1]
bulk = [1,1,0,0,0,0,1]
assert sum(pin) == 0 and pin[0] == pin[1] == pin[-1] == 0
assert all(v[i] == v[-i] for v in (pin, negative, bulk) for i in range(7))
assert cycle_ratio(pin).l > D(".0219")
assert cycle_ratio(negative).u < D("-.0531")
ratio = cycle_ratio(bulk)
assert ratio.l > D(".1011")
assert (ratio*(7*alpha)*(7*alpha)).l > D("1.11")
print("The four-edge term is negative and beats both repeated-index costs")
assert ratio.u < D(".1012") and 1012*28 < 3*10000
assert (7*alpha).u < 4 and ((7*alpha)*(7*alpha)*(7*alpha)*(7*alpha)).u < 343
print("The simultaneous repair beats the entire marked span")

# The line quotient has 27 distinct ternary shifts. Check the tag and tail letters.
def project(x, y, z):
    return ((y-2*x) % 7, (z-3*x) % 7)


shifts = {project(*xyz): xyz[0] for xyz in product((-1, 0, 1), repeat=3)}
assert len(shifts) == 27 and (3, 6) not in shifts
assert all(shifts[project(a, 0, 0)] == a for a in (-1, 0, 1))
print("Whole-fiber matching control and ternary shifts verified")

embedded = [(0,1), (1,0), (2,0), (3,1), (3,2), (2,3), (1,2)]
for i, j in combinations(range(7), 2):
    assert all(dist(a, b) <= 1 for a, b in zip(embedded[i], embedded[j])) == (dist(i, j) == 1)
print("G47 induced cycle in a proper coordinate alphabet verified")

# Exact-type obstruction. Inner tags separate pairs even before using checks.
p = project(1, 0, 0)
assert tuple(2*x % 7 for x in p) not in shifts
assert shifts[1, 2] == shifts[2, 4] == -1 and shifts[5, 3] == 1
for m in range(1, 4):
    normals = list(product(range(7), repeat=m))[1:]
    eligible = dict.fromkeys(product((-1, 0, 1), repeat=m), 0)
    del eligible[(0,)*m]
    for b in normals:
        count = 0
        for z in eligible:
            dot = sum(x*y for x, y in zip(z, b)) % 7
            if dot:
                eligible[z] += 1
                count += 1
                oriented = -dot if dot == 6 else dot
                assert oriented % 7 and (1 + oriented) % 7
        assert 2*3**(m-1) <= count <= 2*4**m
    assert set(eligible.values()) == {6*7**(m-1)}
print("Tag separation, triangle shifts and detection counts through m=3 verified")

# Q -> Q, f(x,y)=(2x,2y+x^2). First check reads input shift.
def encoder(x, y):
    return (2*x % 7, (2*y+x*x) % 7)


counts = []
for x, y in product(range(7), repeat=2):
    count = 0
    for a, b in product((-1, 0, 1), repeat=2):
        if a == b == 0:
            continue
        plus = encoder(x+4*a, y+4*b)
        minus = encoder(x-4*a, y-4*b)
        delta = tuple((i-j) % 7 for i, j in zip(plus, minus))
        assert delta == (2*a % 7, (2*b+2*x*a) % 7)
        if delta in shifts:
            assert shifts[delta] != 0
            count += 1
    counts.append(count)
assert sorted(counts) == [2]*35+[4]*14
print("All 49 derivative graphs replayed with two shared checks")

assert all((i, i) in shifts for i in range(7))
assert shifts[2, 2] == -1 and shifts[5, 5] == 1
lift = [(u, (j+2*u) % 7, (j+3*u) % 7)
        for j, u in product(range(7), repeat=2) if (2*j+u) % 7 < 2]
assert len(lift) == 14
assert all(any(dist(a, b) > 1 for a, b in zip(x, y)) for x, y in combinations(lift, 2))
print("G50 diagonal clique, binary changes and 14-word lift verified")

# Center control. Only the first ternary multiples of p are confusable.
assert [shifts.get(tuple(a*x % 7 for x in p)) for a in range(7)] == [
    0, 1, None, None, None, None, -1]
for a, b in product(range(1, 7), repeat=2):
    assert len({(a*x*x+b*y*y) % 7 for x,y in product(range(7), repeat=2)}) == 7

# Two correction layers. Columns 0..41 serve one later step each,
# 42..47 serve the target 48. A separate basis vector 49 is the seed.
def interaction(i, j, offset):
    i, j = sorted((i, j))
    if i == j:
        return (0, 2)
    if j == 49:
        return ((offset*i % 7 if 42 <= i < 48 else 0), (0 if i == 48 else -1))
    if i < 42:
        return (int(42+i//6 == j), 0)
    return ((i+j+offset) % 7, int(j == 48))


for offset in range(7):
    # q/2=(0,1), so the target needs all six second-layer steps.
    late = list(range(42, 49))
    early = []
    for v in late:
        error = sum(interaction(i, v, offset)[0] for i in [49]+late[:v-42])
        early.extend(6*(v-42)+j for j in range((-error) % 7))
    path = early + late
    for j, v in enumerate(path):
        values = [interaction(i, v, offset) for i in [49]+path[:j]]
        assert tuple(sum(col) % 7 for col in zip(*values)) == (0, 6)
print("Square guard, binary forms and seven two-layer correction walks verified")
