"""Exact upper comparison for prefix-dependent immediate exits."""

from fractions import Fraction as F

if not __debug__:
    raise ValueError("Assertions required")
r = F("335.452343")
h, z = 330 / r, 5 / r
a = F(2, 5)
B = C = S = F(0)
for n in range(1, 501):
    H = h ** (n - 1)
    T = z * (1 - H) / (1 - h)
    B = max((e + (5 - e) * (H + a * T) + (330 - F(5, 2) * e) * B) / r for e in (0, 5))
    C = max(
        (e + (5 - e) * H - e * (1 - a) * T + (330 - F(5, 2) * e) * C) / r
        for e in (0, 5)
    )
    S = z * T + h * S
    total = B + C + (1 - a) * S
    if n == 112:
        assert total == 2 * n * z * H + S > 1
    else:
        assert total < 1
b, c = F(".35"), F(".14")
assert B < b and C < c
assert h**500 < F(".001")
assert F(".91") < z * (1 - h**500) / (1 - h) < z / (1 - h) < F(".918")
assert b + c + (1 - a) * F(".918") ** 2 < 1
for e in (0, 5):
    assert e + (5 - e) * (F(".001") + a * F(".918")) + (330 - F(5, 2) * e) * b < r * b
    assert (
        e + (5 - e) * F(".001") - e * (1 - a) * F(".91") + (330 - F(5, 2) * e) * c
        < r * c
    )
print("PASS only 112 can win, unchanged there, all longer windows covered")
R = F("335.452344")
h, z = 330 / R, 5 / R
B = C = S = F(0)
for n in range(1, 113):
    H = h ** (n - 1)
    T = z * (1 - H) / (1 - h)
    assert 1 - H - a * T <= F(5, 2) * B
    assert 1 - H - (1 - a) * T <= F(5, 2) * C
    S = z * T + h * S
    C = n * z * H
    B = C + a * S
assert 2 * C + S < 1
print("PASS 112 optimal through root bracket")
