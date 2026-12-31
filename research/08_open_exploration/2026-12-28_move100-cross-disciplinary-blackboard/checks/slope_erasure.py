"""Exact tangent bounds and two-step attainable column for G273."""
from fractions import Fraction as F
from itertools import combinations

if not __debug__:
    raise ValueError("Assertions required")


def root_upper(x, b):
    # Upper endpoint of a rational bracket for x^(b/2).
    power = b / 2
    scale = 10**10
    k = int(float(x)**float(power)*scale)+1
    u = F(k, scale)
    assert u**power.denominator >= x**power.numerator
    return u


for b, s, cap, t in [
    (".64", "3.25", ".9994", (14671641, 15938479, 16555464)),
    (".647", "3.259", ".99992", (14619944, 15898874, 16520521)),
    (".65", "3.26", ".99972", (14608918, 15895819, 16525547)),
    (".65", "3.2619", ".999999", (14601862, 15886420, 16511775)),
    (".652", "3.263", ".99994", (14592944, 15882222, 16511923)),
    (".6529", "3.264", ".99998", (14587095, 15877817, 16508277)),
    (".6529", "3.259", ".99922", (14605556, 15902524, 16544715)),
]:
    print("b, s, upper bound", b, s, cap)
    b, s, cap = map(F, (b, s, cap))
    y = [F(a, 10**8) for a in t + t[::-1]]
    y.append(1-sum(y))
    assert min(y) > 0 and (1-b) > 0
    p = [(4-s if j in (0, 2, 4) else s-3) *
         root_upper(36*y[j]*y[(j+1)%7], b)/3 for j in range(7)]
    assert (1-b)*sum(p)+max(b*(p[j-1]+p[j])/(2*y[j]) for j in range(7)) < cap
    assert F(".99")**16 < cap**25


def close(i, j):
    return (i-j) % 7 in (0, 1, 6)


def legal(table):
    for (i, x, j), (a, u, k) in combinations(table, 2):
        if close(i, a) and close(x, u):
            assert j != k and close(j, k)


rows = ["00", "10", "20", "02 15 23 31 36 44 52 64",
        "02 14 22 34 41 46 53 65", "50", "60"]
first = [(int(i), int(x), j) for j, row in enumerate(rows) for i, x in row.split()]
second = [(j, int(z), 0) for j in range(7) for z in
          ("02", "4", "16", "3", "05", "2", "4")[(j+3)%7]]
legal(first)
legal(second)
paths = [(i, x, z) for i, x, j in first for k, z, _ in second if j == k]
assert len(paths) == 31
for a, b in combinations(paths, 2):
    assert any(not close(x, y) for x, y in zip(a, b))

weights = []
for nums, low in [
    ([143,154,159,159,155,145,85], [92839,96044,97031,96243,93445,77102,76760]),
    ([154,163,169,169,163,154,28], [96810,99733,100893,99733,96810,55095,55095]),
]:
    assert sum(nums) == 1000 and min(nums) >= 10 and sum(low) > 600000
    for i in range(7):
        assert F(low[i], 100000)**25 < F(36*nums[i]*nums[(i+1)%7], 10**6)**8
    weights.append(low)
total = sum(weights[0][x]*weights[1][z] for _, x, z in paths)
assert total == 270231142604 > F("3.00256")*300000**2
assert (F(31, 9)/F("2.83"))**25 < F(7, 6)**32
print("attained column sum >", total, "/", 300000**2)

# One step on the whole interval .64 <= b <= .653.
# Here table transitions have form (source, emitted letter, terminal).
square = [(int(i), x, 0) for x, group in enumerate(
    ("02", "4", "16", "3", "05", "2", "4")) for i in group]
legal(square)
y = [F(t, 100000) for t in (14388,15496,15942,15942,15496,14388,8348)]
assert sum(y) == 1 and min(y) > F(".01") and 6*max(y) < 1
a = [root_upper(36*y[i]*y[(i+1)%7], F(".653"))/3-F("1e-9")
     for i in range(7)]
for i in range(7):
    assert 0 < (3*a[i])**2000 < (36*y[i]*y[(i+1)%7])**653
assert sum(a) > 2
assert sum(a[x] for _, x, _ in square) > F("3.0372")
assert F("3.095")*(F("3.2619")-1) >= 7
assert F(28, 9)*(F("3.25")-1) == 7
print("one-step sum > 3.0372 throughout [.64,.653]")
