"""Exact scalar checks and small seed lower envelopes for SEED_VOLUME."""
from itertools import product


def merged(t):
    return [t[i] + max(t[i-1], t[(i+1) % 7]) for i in range(7)]


def compositions(m, n):
    if n == 1:
        yield (m,)
    else:
        for i in range(m+1):
            for rest in compositions(m-i, n-1):
                yield (i,) + rest


# Integer enclosures for 2^(359/500) and k^(359/500).
scale = 10**10
def floor_power(k):
    lo, hi = 0, 8*scale
    goal = k**359 * scale**500
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**500 <= goal:
            lo = mid
        else:
            hi = mid
    return lo


powers = [floor_power(k) for k in range(8)]
for t in product(range(2), repeat=7):
    k = sum(t)
    if k in (0, 7):
        continue
    d = merged(t)
    # k=1 has an exact integer RHS.
    assert sum(powers[j] for j in d) >= 3*(powers[k]+int(k > 1))
assert 7**500 * 2**359 < 3**500 * 7**359
assert 7**500 * 1000**359 < 3**500 * 3258**359
print("126 proper supports, full penalty and lower rate comparison verified")

f = [0, 3, 5, 7]
for n in range(1, 5):
    if n > 1:
        g = [0]
        for m in range(1, 13):
            best = 7**n+1
            for t in compositions(m, 7):
                if t[0] != max(t):  # rotate a maximum to zero
                    continue
                d = merged(t)
                if max(d) < len(f):
                    best = min(best, sum(f[i] for i in d))
            if best > 7**n:
                break
            g.append(best)
        f = g
    assert f[-1]**2 > 21**n
    for m, v in enumerate(f[1:], 1):
        if v**2 <= 21**n:
            # Use T > 33/10, so 7T/3 > 77/10.
            assert (7**n*m)**2 * 10**n < v*v*77**n
    print(n, f)
