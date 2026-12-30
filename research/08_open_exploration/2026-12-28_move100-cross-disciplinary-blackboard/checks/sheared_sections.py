"""Integer controls for the shear, permutation estimates and center changes."""
from itertools import combinations, permutations, product
from math import comb
from sum_cliques import syndrome, T

if not __debug__:
    raise RuntimeError("enable assertions")


def triangle():
    words = list(product(range(7), repeat=2))
    for slope, a in product((2, 3, 4, 5), range(7)):
        for x, y in words[1:]:
            assert any(v % 7 in (2, 3, 4, 5)
                       for v in (x, y, slope*x, slope*y+a*x))
        # Count hits for every translation by collecting residuals.
        for i, j in permutations((0, 1)):
            for k, l in permutations((0, 1)):
                for h in (lambda x, y: (2*x, 2*y),
                          lambda x, y: (x*y, x*x+y),
                          lambda x, y: (0, 0)):
                    counts = [0]*49
                    for u in words:
                        v = h(*u)
                        x = (v[k]-slope*u[i]) % 7
                        y = (v[l]-slope*u[j]-a*u[i]) % 7
                        counts[7*x+y] += 1
                    yield sum(c*c for c in counts)


def centers():
    errors = list(product(T, repeat=5))
    good = {s: {e for e in errors if all(
        (s+e[-1]-f[-1]) % 7 < 3 for f in errors
        if f != e and syndrome(*e) == syndrome(*f))}
        for s in range(3, 7)}
    for s, t in ((4, -1), (5, 1)):
        assert good[s] == {(0,)*5, (0, 0, 0, 0, t)}
    four = [(1, -1, 1, 0, -1), (-1, 1, -1, -1, -1),
            (1, 1, 1, 1, -1), (-1, -1, -1, -1, -1)]
    assert set(four) <= good[3]
    assert {tuple(-v for v in e) for e in four} <= good[6]
    assert all(any(abs(x-y) == 2 for x, y in zip(e, f))
               for e, f in combinations(four, 2))
    print("single-block choices including original", [len(v) for v in good.values()])


for m in range(1, 101):
    for r in range(1, m+1):
        assert m*comb((m-1)//2, r-1) <= comb(m, r)
moments = list(triangle())
for i in range(3):
    values = moments[i::3]
    print("sum of squared hits, trials", sum(values), len(values)*49)
    assert 2*sum(values) <= 7*len(values)*49
centers()
