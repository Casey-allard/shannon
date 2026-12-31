from fractions import Fraction


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = Fraction(lo)
        hi = lo if hi is None else Fraction(hi)
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        return Iv(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __mul__(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        ps = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Iv(min(ps), max(ps))

    def __truediv__(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        assert o.lo > 0 or o.hi < 0
        return self * Iv(Fraction(1, 1) / o.hi, Fraction(1, 1) / o.lo)


def f(x: Fraction) -> Fraction:
    return x**3 - 2 * x**2 - x + 1


def main() -> None:
    # 1. Isolate unique root u = 1/(2 cos(pi/7)) of u^3 - 2u^2 - u + 1 = 0 in [1/2, 3/5]
    lo, hi = Fraction(1, 2), Fraction(3, 5)
    assert f(lo) > 0 > f(hi)
    U0 = Iv(lo, hi)
    assert (Iv(3) * U0 * U0 - Iv(4) * U0 - Iv(1)).hi < 0  # strictly decreasing on [1/2, 3/5]
    for _ in range(60):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    U = Iv(lo, hi)
    assert f(U.lo) > 0 > f(U.hi)

    # 2. Exact algebraic expressions in Q(u): c_k = 2 cos(2*pi*k/7)
    cs = {
        0: Iv(2),
        1: Iv(1) + U - U * U,           # 1/u^2 - 2
        2: U - Iv(1),                   # c_1^2 - 2
        3: U * U - Iv(2) * U - Iv(1),   # -1/u
    }
    w = {
        0: (Iv(1) + Iv(2) * U) / Iv(7),
        1: (Iv(2) - U * U) / Iv(7),
        2: (U * U - U + Iv(1)) / Iv(7),
        3: Iv(0),
    }
    for j in (0, 1, 2):
        assert w[j].lo > 0

    assert min(w[j].lo for j in (1, 2)) * 3 > w[0].hi
    # Sum of squared coefficient moduli of (z-1)(z-z_{-1}).
    c = Fraction(1, 40)
    norm_sq = Iv(4) + cs[1]
    assert norm_sq.hi <= 6
    assert 2 * 6 * c <= Fraction(1, 3)

    # 4. Exact bounds on d_j for j = 1, 2
    d = {}
    for j in (1, 2):
        p_pos_sq = (Iv(2) - cs[j]) * (Iv(2) - cs[j + 1])
        p_neg_sq = (Iv(2) - cs[j]) * (Iv(2) - cs[j - 1])
        t1 = p_pos_sq * (w[j] - w[j - 1]) / (w[j] + w[j - 1])
        t2 = p_neg_sq * (w[j] - w[j + 1]) / (w[j] + w[j + 1])
        d[j] = Iv(1) + Iv(c) * (t1 + t2)

    q = max(d[1].hi, d[2].hi)
    assert d[2].hi <= Fraction(99, 100)
    assert d[1].lo > Fraction(99, 100)  # d_1 > 0.99, so 0.99 does not hold for j=1
    assert q < Fraction(199, 200) < 1   # certified q < 0.995 < 1

    # For K=29/4 and gamma=1/800, q^399 K < 1 certifies
    # gamma <= -log(q)/(2 log(K/q)).
    assert 4 * (1 + w[1].hi / w[0].lo) < Fraction(29, 4)
    assert Fraction(29, 4) * Fraction(199, 200)**399 < 1
    print("Intervals certify r_min > 1/3, q <= 199/200 and exponent 1/800.")


if __name__ == "__main__":
    main()
