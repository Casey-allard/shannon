"""Integer phase histograms and order checks. Run with python3 -I -B."""
from itertools import product, combinations
from math import log, isclose

if not __debug__:
    raise RuntimeError("enable assertions")


def separated(words, q):
    assert all(any(1 < (x-y) % q < q-1 for x, y in zip(a, b))
               for a, b in combinations(words, 2))


def hist(words, k):
    out = [0]*7
    for w in words:
        out[sum(x*y for x, y in zip(k, w)) % 7] += 1
    return out


board = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1),
         (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
separated(board, 7)
assert len({tuple((x+y) % 7 for x, y in zip(w, e))
            for w in board for e in product(range(2), repeat=2)}) == 40
lines = [[(t, (2*t+s) % 7) for t in range(7)] for s in range(7)]
for line in lines:
    separated(line, 7)
for k in product(range(-1, 2), repeat=2):
    assert len({tuple(hist(line, k)) for line in lines}) == 1
assert all(hist(line, (-2, 1))[s] == 7 for s, line in enumerate(lines))
# Shift the last two coordinates separately for each of the ten prefixes.
codes = [[w+t for i, w in enumerate(board) for t in lines[(i*b) % 7]]
         for b in (0, 1)]
for code in codes:
    separated(code, 7)
assert codes[0] != codes[1]
for k in product(range(-1, 2), repeat=4):
    assert hist(codes[0], k) == hist(codes[1], k)
assert hist(codes[0], (0, 0, -2, 1)) != hist(codes[1], (0, 0, -2, 1))
# Exponent comparison by raising to denominator 10000.
assert 10000**10000 * 3**9821 * 2**179 * 1000**10000 < (
    3258**10000 * 9821**9821 * 179**179)


assert 100**100 * 7**29 * 1000**100 < 3258**100 * 29**29 * 71**71


def check(q, rate):
    g, c, ell = log(q), log(rate), log(q/2)
    def f(x):
        return x*log((q-2)/(2*x)) - (1-x)*log(1-x)
    a = 2/3
    x = (q-2)/(3*q-2)
    assert ell-f(x) < c
    b = a - (c-(1-a)*(ell-f(x)))/g
    assert 0 < b < a
    sp = b+(1-a)*x
    assert isclose(sp, a+(1-a)*log(q*q/(3*q-2))/g-c/g)
    lo, hi = 0, x
    for _ in range(60):
        mid = (lo+hi)/2
        if f(mid) < ell-c:
            lo = mid
        else:
            hi = mid
    ps = a*(1-c/g)+(1-a)*lo
    assert ps > sp
    print(q, rate, 'S then P', sp, 'P then S', ps)


for r in (3.2588588840205, 3.3176672073940954):
    check(7, r)
check(5, 5**.5)
