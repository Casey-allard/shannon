"""Enclose the recursive five-letter dual. Standard library only."""
from decimal import Decimal as D, getcontext
from functools import lru_cache
from itertools import combinations, product
from math import prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions")
getcontext().prec = 56


class I:
    """Decimal intervals. Widen nearest-rounded operations by one neighbor."""
    def __init__(self, a, b=None):
        self.l, self.u = D(a), D(a if b is None else b)
        assert self.l <= self.u

    def __neg__(self):
        return I(-self.u, -self.l)

    def __add__(self, y):
        y = iv(y)
        if y.zero():
            return self
        if self.zero():
            return y
        return widen(self.l+y.l, self.u+y.u)

    __radd__ = __add__

    def __sub__(self, y):
        return self+(-iv(y))

    def __rsub__(self, y):
        return -self+y

    def __mul__(self, y):
        y = iv(y)
        if self.zero() or y.zero():
            return I(0)
        p = [a*b for a in (self.l, self.u) for b in (y.l, y.u)]
        return widen(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = iv(y)
        assert y.l > 0
        return self*widen(1/y.u, 1/y.l)

    def __rtruediv__(self, y):
        return iv(y)/self

    def zero(self):
        return self.l == self.u == 0

    def sqrt(self):
        assert self.l > 0
        return widen(self.l.sqrt(), self.u.sqrt())

    def log(self):
        assert self.l > 0
        return widen(self.l.ln(), self.u.ln())

    def exp(self):
        return widen(self.l.exp(), self.u.exp())


def iv(a):
    return a if isinstance(a, I) else I(a)


def widen(a, b):
    return I(a.next_minus(), b.next_plus())


u = I(".5549581320873711", ".5549581320873713")
for a in (u.l, u.u):
    assert (a*a*a-2*a*a-a+1 > 0) == (a == u.l)
K = [(1+4*u)/5, (2+u)/5, 2*u/5, I(0)]


def dist(x, y):
    return min((x-y) % 7, (y-x) % 7)


def weight(s):
    return prod(K[dist(x, y)] for x, y in combinations(s, 2))


def cholesky(p):
    n = len(p)
    L = [[I(0) for _ in p] for _ in p]
    for j in range(n):
        for i in range(j, min(j+3, n)):
            v = p[i][j]-sum(L[i][k]*L[j][k] for k in range(j))
            assert v.l > 0
            L[i][j] = v.sqrt() if i == j else v/L[j][j]
    assert all(p[i][j].zero() for i in range(n) for j in range(n) if abs(i-j) > 2)
    return L


@lru_cache(None)
def factor(h):
    xs = list(range(7)) if not h else [x for x in range(-2, 3)
                                        if all(dist(x, a) <= 2 for a in h)]
    p = [[sum(weight(h+(x, y)+s) for s in product(range(7), repeat=3-len(h)))
          for y in xs] for x in xs]
    z = sum(map(sum, p))
    p = [[v/z for v in row] for row in p]
    if not h:
        a, b = 14*p[0][1], 14*p[0][2]
        y = (1+(1-2*a).sqrt())/2
        x = (1-y-((1-y)*(1-y)-2*b).sqrt())/2
        assert x.l > 0 and (1-x-y).l > 0
        t = [x, y, 1-x-y]+[I(0)]*4
        # Equality by autocorrelation, including diagonal by normalization.
        L = [[t[(i-j) % 7]/I(14).sqrt() for j in xs] for i in xs]
        L = [r+s for r, s in zip(L, L[::-1])]
    else:
        a = cholesky(p)
        b = cholesky([r[::-1] for r in p[::-1]])[::-1]
        L = [[v/I(2).sqrt() for v in r+s] for r, s in zip(a, b)]
    c = list(map(sum, zip(*L)))
    m = [v*v for v in c]
    V = [[v*z/sum(row) for v, z in zip(r, c)] for r, row in zip(L, p)]
    return xs, p, L, c, m, V


def canon(h):
    return min(h, tuple(-x for x in h))


def verify(n, lower=None, profile=None, previous=(), savings=False, loss=None):
    rows = {}
    prices = []
    file = "history_dual.txt" if not profile else "endpoint_dual.txt"
    if savings:
        file = "savings_dual.txt"
    unit = 100000 if not profile else 100000000
    for line in Path(__file__).with_name(file).read_text().splitlines():
        data = line.split()
        if profile and data.pop(0) != profile:
            continue
        d, key, *entries = data
        if int(d) != n:
            continue
        if key == "prices":
            slope = I(entries[0])
            assert slope.l >= 3
            center_penalty = slope-I(2).log()-(slope*(slope-2*I(2).log())).sqrt()
            slack = (-I("1.95")*slope).exp()
            if savings:
                beta = I(entries[1])
                zeta = I(int(entries[2]))/unit
                assert 0 < beta.l <= beta.u < 1 and zeta.l >= 0
                entries = entries[2:]
            prices = [I(int(v))/unit for v in entries[1:]]
            assert len(prices) == len(previous) == n-1 and all(v.l >= 0 for v in prices)
        else:
            h = () if key == '*' else tuple(map(int, key.split(',')))
            rows[h] = [I(int(v))/unit for v in entries]

    rate_loss = (1+2*u if profile == "theta" else I(7)/I("3.25")).log()

    if loss is not None:
        rate_loss = loss

    @lru_cache(None)
    def node(h):
        xs, p, L, c, m, V = factor(h)
        data = iter(rows.pop(h) if n > 1 else [I(0)]*len(c))
        r = [next(data) for _ in c]
        norm = sum(v*x.exp() for v, x in zip(m, r)).log()
        r = [x-norm for x in r]
        if len(h) == n-1:
            g = [[(z/v).log() if not v.zero() else I(0)
                  for v, z in zip(row, c)] for row in L]
            if profile:
                for j in range(len(c)):
                    ids = [i for i in range(len(xs)) if not L[i][j].zero()]
                    if len(ids) < 3:
                        assert all(dist(xs[i], xs[k]) < 2 for i in ids for k in ids)
                        continue
                    assert len(ids) == 3
                    mid, = [i for i in ids if all(dist(xs[i], xs[k]) <= 1 for k in ids)]
                    # Penalty on every full triple, plus one on its center.
                    for i in ids:
                        g[i][j] -= slack
                    g[mid][j] -= center_penalty
            sign = g
        if len(h) < n-1 or savings:
            g = [[next(data) if not v.zero() else I(0) for v in row] for row in L]

            def child(x, y):
                if not h:
                    return node((0,))[(y-x+3) % 7-3]
                a = h+(x,)
                return node(canon(a))[y if a == canon(a) else -y]

            # Subtract the largest possible log-normalization error at this node.
            loss = D(0)
            for i, x in enumerate(xs):
                for j, y in enumerate(xs[:i+1]):
                    if p[i][j].zero():
                        continue
                    z = sum(a*b*((s+t)/2).exp() for a, b, s, t in zip(
                        L[i], L[j], g[i], g[j]))/p[i][j]
                    if len(h) == n-1:
                        excess = z.log()-zeta*int(dist(x, y) == 2)
                    else:
                        excess = z.log()-(child(x, y)+child(y, x))/2
                        if profile and dist(x, y) == 2:
                            excess += prices[len(h)]
                    loss = max(loss, excess.u)
            g = [[x-loss for x in row] for row in g]
            if len(h) == n-1:
                g = [[(1-beta)*a+beta*(b-rate_loss) for a, b in zip(s, t)]
                     for s, t in zip(g, sign)]
        assert next(data, None) is None
        return {x: sum(a*(b+d) for a, b, d in zip(row, r, v))
                for x, row, v in zip(xs, V, g)}

    root = min(x.l for x in node(()).values())
    assert not rows
    if profile:
        adjusted = I(root)+sum(v*I(d) for v, d in zip(prices, previous))
        if savings:
            cost = beta*slope+(1-beta)*zeta
            bound = (adjusted-I(".01")*cost)/(1-beta)
            assert bound.l > D(lower), (n, bound.l)
            print(profile, "stage", n, "shortfall credit above", lower)
            return
        bound = (adjusted-rate_loss)/slope
        assert bound.l > D(lower), (n, bound.l)
        print(profile if loss is None else "reused certificate", "stage", n, "twos above", lower)
        return
    assert root > D(lower), (n, root)
    print("Stage", n, "root above", lower)


if __name__ == "__main__":
    for stage, margin in enumerate([".8995", ".8334", ".8060", ".7910"], 1):
        verify(stage, margin)
    for w, rho in [(I(7)/I("3.25"), ".00058"), (1+2*u, ".00204")]:
        d = I(".7910")-w.log()
        assert d.l > 0 and (d*d/(2*I(2).log()*I(2).log())).l > D(rho)
        print("Two fraction above", rho)


    # One common triple with exchangeable conditional law fails even the pair tests.
    tests = [((0, 0, 0), [11716, -156203, 915285]),
             ((0, 0, 1), [57482, -108267, 349844]),
             ((0, 1, 1), [-118, 141, -299]),
             ((1, 1, 1), [-10747, 8285, -10747])]


    def allocated(s, x):
        a, b, c = [s.count(i) for i in range(3)]
        if a and c:
            share = 1
        elif b == 5:
            share = 1-2*x[0]
        elif not b:
            share = x[0]
        else:
            share = x[a+c] if a+c <= 2 else 1-x[b]
        return weight(s)*share/prod([K[0]]*10)


    for x in product([I(0), I(".5")], [0, 1], [0, 1]):
        total = sum(allocated(h+(i, j), x)*v[i]*v[j]
                    for h, v in tests for i, j in product(range(3), repeat=2))
        assert (total/10**12).u < D("-.000912")
    print("Shared triple conditional pair obstruction OK")


    # Center-aware entropy tests, in order so only established distances are used.
    for profile, margins in [
        ("general", [".02293", ".00806", ".00276", ".00101"]),
        ("theta", [".02925", ".01315", ".00615", ".00336"]),
    ]:
        for n, lower in enumerate(margins, 1):
            verify(n, lower, profile, margins[:n-1])
        print(profile, "sum of ten fractions above",
              sum((4-j)*D(v) for j, v in enumerate(margins)))

        credits = ([None, ".0178", ".0088", ".0069"] if profile == "general"
                   else [None, None, ".0228", ".0161"])
        for n, credit in enumerate(credits, 1):
            if credit is not None:
                verify(n, credit, profile, margins[:n-1], savings=True)
