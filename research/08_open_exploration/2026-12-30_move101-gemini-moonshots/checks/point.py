"""Check a theta-optimal primal vanishing at the origin, using integers only."""
from itertools import product, combinations

# Entries in 1,r,r^2 with r = 2 cos(2 pi/7), up to a common scale.
DATA = [
    (74600, -9064, -27864),
    (-179584, 42992, 81412),
    (81721, -22355, -35681),
    (-13, 1105, 13),
    (-208, 884, 364),
    (-3770, 520, 1430),
    (3744, -1248, -2496),
    (-6240, 1560, 3120),
    (-3540, 3408, 1728),
    (520, -1456, -988),
    (-13482, 3426, 5424),
    (-6240, -1560, 1560),
    (0, -1248, -1248),
    (-39020, 21668, 25644),
    (-45282, 8380, 21498),
    (-13326, 7417, 4579),
    (-1092, -1105, -13),
    (0, 0, 0),
    (0, 0, 0),
    (-156, -884, -364),
    (2340, -520, -1430),
    (0, 0, 0),
    (0, -3120, -1560),
    (1812, -3324, -3408),
    (-1508, 1456, 988),
    (9192, -774, -3630),
    (1560, 0, 0),
    (-1248, 0, 0),
    (1456, 0, 0),
    (-3276, 0, 0),
    (-1040, 0, 0),
    (1820, 0, 0),
    (15652, 0, 0),
    (2288, 0, 0),
    (0, 0, 0),
    (-1612, 0, 0),
    (1092, 0, 0),
    (0, 0, 0),
    (884, 0, 0),
    (520, 0, 0),
    (0, 0, 0),
    (-936, 0, 0),
    (-624, 0, 0),
    (10920, 0, 0),
    (-780, 0, 0),
    (52, 0, 0),
]

V = list(product(range(7), repeat=2))
K = [a for a in V if set(a) & {3, 4}]


def orbit(a, b):
    return min(tuple(sorted(((s*u[i] % 7, t*u[1-i] % 7) for u in (a, b))))
               for s, t, i in product((-1, 1), (-1, 1), range(2)))


keys = sorted({orbit(a, b) for a in K for b in K})
assert len(keys) == len(DATA)
table = dict(zip(keys, DATA))
H = [[table[orbit(a, b)] for b in K] for a in K]

# Isolate r in (1,2), where its cubic is strictly increasing.
den = 10**12
lo = 1246979603717
hi = lo + 1


def cubic(x):
    return x**3 + den*x*x - 2*den**2*x - den**3


assert cubic(lo) < 0 < cubic(hi)
# Lower matrix for den^2 H by a diagonal-dominance allowance.
M = []
for i, row in enumerate(H):
    m = [a*den**2 + b*lo*den + c*lo**2 for a, b, c in row]
    m[i] -= sum(abs(b)*den + abs(c)*(hi**2-lo**2) for _, b, c in row)
    M.append(m)

# Fraction-free elimination, upper triangle only.
prev = 1
for k, row in enumerate(M):
    assert row[k] > 0
    for i in range(k+1, len(K)):
        for j in range(i, len(K)):
            M[i][j], rem = divmod(row[k]*M[i][j] - row[i]*row[j], prev)
            assert rem == 0
    prev = row[k]

# Expand r = w + w^-1, w a primitive seventh root. Reduce exponents mod 7.
dot = {x: [(a*x[0]+b*x[1]) % 7 for a, b in K] for x in V}
count = 0
for x, y in combinations(V, 2):
    if any((u-v) % 7 not in (0, 1, 6) for u, v in zip(x, y)):
        continue
    count += 1
    coeff = [0]*7
    for u, row in zip(dot[x], H):
        for v, (a, b, c) in zip(dot[y], row):
            for e, w in enumerate((a+2*c, b, c, 0, 0, c, b)):
                coeff[(e+u-v) % 7] += w
                coeff[(e+u) % 7] -= w
                coeff[(e-v) % 7] -= w
                coeff[e] += w
    assert len(set(coeff)) == 1
assert count == 196
print("Positive definite on 24 frequencies. All 196 edges vanish.")
