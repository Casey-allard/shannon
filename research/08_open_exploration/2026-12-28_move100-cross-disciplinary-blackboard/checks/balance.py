"""Check the contiguous cut and every incidence of the redistributed base."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions required")

c = F(901, 1000)
assert 8*c**3 - 4*c**2 - 4*c + 1 > 0
assert (7*c/(1+c))**73 < 7**45


def verify(p, t, balanced):
    a = F(p, 4*p+t)
    R, U, V, W = [[(j, i) for i in range(n)]
                  for j, n in enumerate((2*p, p, p, t))]
    rows = []
    third = F(1, 3)
    half = F(1, 2)
    for level in R, U, V, W:
        for i in range(0, len(level), 3):
            rows.extend([dict.fromkeys(level[i:i+3], third) for _ in (1, 2)])
    order = list(range(p))
    if balanced:
        long = [i for i in range(p) if (i+1)*t//p > i*t//p]
        short = [i for i in range(p) if (i+1)*t//p == i*t//p]
        order = [0]*p
        for j, i in enumerate(long + short):
            order[i] = j
    assert sorted(order) == list(range(p))
    y = [half]
    for i, j in enumerate(order):
        need = (2 + (j < t))*a
        share = (1-need)/2
        rows.append({U[(j+1)%p] if balanced else U[j]: need, R[2*i]: share, R[2*i+1]: share})
        for h in (2*i, 2*i+1):
            rows.append({R[h]: y[-1], R[h-1]: 1-y[-1]})
            y.append(y[-1] + share - a)
        if balanced:
            assert y[-1] == half + a*F(((i+1)*t) % p, p)
    assert y[-1] == half
    for j in range(p):
        demand = (1+(j < t))*a
        rows.append({V[j]: demand, U[j]: half, U[(j+1)%p]: half-demand})
    for j in range(t):
        rows.append({W[j]: a, V[j]: (1-a)/2, V[(j+1)%t]: (1-a)/2})
    for level in (V[t:], W):
        for j, b in enumerate(level):
            rows.append({b: half, level[j-1]: half})
    assert len(rows) == 5*(4*p+t)//3 + p
    if not balanced:
        S = set(R[:2*t]+U[:t]+V[:t]+W)
        assert sum(not S.isdisjoint(row) for row in rows) == 28*t//3+2*(t<p)
        return
    loads = dict.fromkeys(R+U+V+W, 0)
    for row in rows:
        assert sum(row.values()) == 1 and min(row.values()) >= 0
        for b, v in row.items():
            loads[b] += v
    assert set(loads.values()) == {5*third+a}


for p, t in ((3, 3), (6, 3), (51, 48), (3000, 2919)):
    for balanced in (False, True):
        verify(p, t, balanced)
print("Contiguous cuts and fractional row allocations checked")
