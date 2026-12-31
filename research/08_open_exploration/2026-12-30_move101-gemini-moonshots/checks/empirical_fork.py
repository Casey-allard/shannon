"""Exact controls for the maximum identity and prefix penalty."""
from fractions import Fraction as F
from itertools import accumulate, product
from math import comb


def running_maximum(steps):
    return max(accumulate(steps, initial=0))


def maximum_check(p, n):
    expected = F(0)
    for bits in product((0, 1), repeat=n):
        steps = tuple(p - bit for bit in bits)
        total = F(0)
        for i in range(n):
            rotation = steps[i:] + steps[:i]
            total += running_maximum(rotation) - running_maximum(rotation[:-1])
        assert total == max(0, sum(steps))
        expected += running_maximum(steps) * p**sum(bits) * (1-p)**(n-sum(bits))
    formula = F(0)
    for i in range(1, n+1):
        j = int(i*p)
        formula += comb(i-1, j) * p**(j+1) * (1-p)**(i-j)
    assert expected == formula


def penalty_check():
    # 0.55 < u < 0.56, s=1+2u. Bound E exp(g - cost/2)
    # by (7/3)(1+2u sqrt(u))/s^2 with sqrt(u)<3/4.
    assert F(7, 3)*(1+2*F(56, 100)*F(3, 4)) < F(21, 10)**2
    # For g=log(T/R), exp(g) <= 7/(3*2.10).
    # The extra exponential moment therefore works even with eta=1.


if __name__ == "__main__":
    penalty_check()
    for prob in (F(1, 2), F(10, 19), F(2, 3)):
        for length in range(1, 9):
            maximum_check(prob, length)
    print("PASS: tilted moment and 1530 rational walk paths including ties")
