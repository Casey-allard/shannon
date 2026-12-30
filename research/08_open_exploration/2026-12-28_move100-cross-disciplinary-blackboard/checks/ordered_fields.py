"""Exact syndrome counts and dual witnesses for ORDERED_FIELDS.md."""
from collections import Counter
from itertools import product

if not __debug__:
    raise RuntimeError("enable assertions")


def syndrome(x):
    i, j, k, l, m = x
    return (i+k+l+3*m) % 7, (j+2*k+4*l+m) % 7


def profile(coupled):
    hard = Counter()
    counts = [Counter() for _ in range(10)]
    errors = list(product((-1, 0, 1), repeat=5))
    for x, y in product(errors, repeat=2):
        a, b = syndrome(x)
        c, d = syndrome(y)
        if coupled:
            c, d = (c+x[0]) % 7, (d+x[1]) % 7
        hard[a, b, c, d] += 1
        z = x+y
        w = 1 << z.count(0)
        for i, v in enumerate(z):
            counts[i][a, b, c, d] += w if v else w//2
    assert hard[0, 0, 0, 0] == 1 and len(hard) == 7**4
    assert all(len(h) == 7**4 and sum(h.values()) == 3*4**9 for h in counts)
    low = min(min(h.values()) for h in counts)
    active = [(h, z) for h in counts for z, v in h.items() if v == low]
    # Average over active rows and all translations by the code.
    for y, multiplicity in hard.items():
        total = sum(h[tuple((a-b) % 7 for a, b in zip(z, y))] for h, z in active)
        assert total <= len(active)*low*multiplicity
    return low, len(active)


assert 2*7**10*1000**10 > 3*(2*3318)**10
assert profile(False) == (187, 112)
assert profile(True) == (189, 2)
print("Both power-stationarity witnesses verified. Floors 187/512 and 189/512.")
