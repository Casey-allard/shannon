"""Check transfer constants and small instances of the counting congruence."""
from fractions import Fraction
from collections import defaultdict
from math import comb

if not __debug__:
    raise RuntimeError("enable assertions")


def cost(n, d):
    counts = [1]+[0]*d
    for _ in range(n):
        counts = [sum(counts[max(0, j-6):j+1]) for j in range(d+1)]
    return sum(counts[j]*(7**((d+6-j)//6)-1) for j in range(1, d+1))


def constants():
    t = Fraction(43, 100)
    assert 7*t**6 < 1
    P = sum(t**i for i in range(7))
    assert P**125 < Fraction(32562, 10000)**125*t**92
    assert P**500 < Fraction(33173, 10000)**500*t**379
    # The sharper slope can be used in a contradiction assuming theta.
    for n in (25, 50, 100, 200):
        d = 92*n//125
        B = cost(n, d)
        assert B < 7*Fraction(32562, 10000)**n
        print("length, degree, deletion allowance", n, d, B)


def examples():
    # Count admissible complements by integer subset DP.
    n, d, q = 3, 1, 49
    B = cost(n, d)
    assert B == 18
    for step in (1, 23, 101):
        counts = [defaultdict(int) for _ in range(B+1)]
        counts[0][(0,)*n] = 1
        X = [tuple((i*step % (7**n))//(7**j) % 7 for j in range(n))
             for i in range(q+B)]
        assert len(set(X)) == q+B
        for i, x in enumerate(X):
            for k in range(min(i+1, B), 0, -1):
                for a, num in counts[k-1].items():
                    counts[k][tuple((s+t) % 7 for s, t in zip(a, x))] += num
        target = tuple(sum(col) % 7 for col in zip(*X))
        assert sum(counts[B].values()) == comb(q+B, B)
        good = counts[B][target]
        assert good % 7 == 1
        print("Step, eligible subsets", step, good)


if __name__ == "__main__":
    constants()
    examples()
