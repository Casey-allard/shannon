"""Rational check of two pointwise majorants. No optimizer needed."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("enable assertions")
ch = run_path(str(Path(__file__).with_name("chiral_triangle.py")))
cyclo = ch["r"]
lo, hi = (Q(cyclo[k], cyclo["den"]) for k in ("lo", "hi"))


def bound(x, upper):
    return sum(a*(hi if (a > 0) == upper else lo)**i for i, a in enumerate(x))


def cos_bounds(t):
    j = t % 7
    c = cyclo["cos2"][min(j, 7-j)]
    return bound(c, False)/2, bound(c, True)/2


def sin_bounds(t):
    j = t % 7
    if not j:
        return Q(0), Q(0)
    # Rounded down candidates. Verify via exact squared bounds.
    a = Q([0, 781831, 974927, 433883][min(j, 7-j)], 10**6)
    b = a+Q(1, 10**6)
    c, d = map(abs, cos_bounds(j))
    assert a*a < 1-max(c, d)**2 <= 1-min(c, d)**2 < b*b
    return (a, b) if j < 4 else (-b, -a)


den = ch["mul"](ch["L"], ch["D"])


def interval(a, b, c):
    # chiral_triangle stores F*(3D/T), T=7/L
    x = ch["p"][a % 7, b % 7, c % 7]
    return (7*bound(x, False)/(3*bound(den, True)),
            7*bound(x, True)/(3*bound(den, False)))


def weight(k):
    k %= 7
    return bound(ch["B"][min(k, 7-k)], False)/bound(ch["L"], True)


freq = [(0, 1), (0, 2), (1, -2), (1, -1), (1, 0),
        (1, 1), (2, -2), (2, -1), (2, 0)]
tables = {
    "offset": [529000, -45909, 160191, -44570, 11829, -60600, 10620,
               60753, 0, -45909, 160191, 138801, -75968, 123987, 0,
               -60600, -10620, -44570, 11829],
    "orientation": [657000, 97311, -46863, -54004, -67719, -261965, 0,
                    97311, -46863, 97311, 46863, -261965, 0, -54004,
                    -67719, -261965, 0, -54004, 67719],
}
for name, table in tables.items():
    coeff = [Q(v, 10**6) for v in table]
    terms = list(zip(freq, coeff[1::2], coeff[2::2]))
    assert len(terms) == 9
    for (i, j), a, b in terms:
        ks = (-i-j, i, j)
        assert max(map(abs, ks)) <= 2
        divisor = 3 if 0 in ks else 2
        w = weight(i)*weight(j)*weight(-i-j)
        assert (a*a+b*b)*divisor**2 < 4*w*coeff[0]**2
    gaps = []
    for y, z in product(range(7), repeat=2):
        lower = coeff[0]
        for (i, j), a, b in terms:
            t = i*y+j*z
            lower += min(a*c for c in cos_bounds(t))
            lower += min(b*s for s in sin_bounds(t))
        left = interval(0, y, z)
        right = interval(1, y, z) if name == "offset" else interval(0, -y, -z)
        gaps.append(lower-max(left[1]-right[0], right[1]-left[0])/2)
    assert min(gaps) > Q(1, 2000)
    print(name, "49 ordered differences and nine Fourier pairs certified", coeff[0])

# Bound the normalized mass when several arguments share a random
# letter, with arbitrary offsets. Simultaneous translation invariance
# reduces two-source patterns to pair marginals, one source to peak.
from itertools import combinations
R = range(7)
triples = list(product(R, repeat=3))


def major(kind, xyz):
    x, y, z = xyz
    l = interval(x, y, z)
    r = interval(-x, -y, -z)
    return combine(l, r, kind == 'orientation')


def combine(a, b, diff):
    if diff:
        return (max(0, a[0]-b[1], b[0]-a[1])/2,
                max(a[1]-b[0], b[1]-a[0])/2)
    return ((a[0]+b[0])/2, (a[1]+b[1])/2)


def offset(t):
    x, y, z = t
    def signed(d):
        return combine(interval(d*x, d*y, d*z),
                       interval(d*(x+1), d*y, d*z), True)
    return combine(signed(1), signed(-1), False)


for label, table, cap in (
    ('S', {t: major('average', t) for t in triples}, Q(1001, 1000)),
    ('orientation', {t: major('orientation', t) for t in triples}, Q(413, 1000)),
    ('offset', {t: offset(t) for t in triples}, Q(366, 1000)),
):
    mu = sum(v[0] for v in table.values())/343
    assert 0 < mu <= sum(v[1] for v in table.values())/343 < cap
    assert max(v[1] for v in table.values()) < 9*mu
    for i, j in combinations(range(3), 2):
        for a, b in product(R, repeat=2):
            assert sum(v[1] for t, v in table.items()
                       if (t[i], t[j]) == (a, b)) < 7*3*mu
    print(label, "translated-tree tests passed, numerical mean", float(mu))
