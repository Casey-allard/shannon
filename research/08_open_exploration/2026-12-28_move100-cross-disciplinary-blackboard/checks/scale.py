"""Exact macroscopic join obstruction and comparison at the Ocean benchmark."""

from fractions import Fraction as F

if not __debug__:
    raise ValueError("Assertions required")

target = F("3.25885888402") ** 5
# Bound the common-term recursion above and below at a proposed slope.
scale = 10**40


def iterate(c, upper):
    x = F(1, 66 * 2**30)
    b = F(".119")
    assert 2 * b > (c + b * x) ** 2 - 1
    y = 1 + c * x + (b * x**2 if upper else 0)
    s = -1 if upper else 1
    for _ in range(30):
        y = s * F((s * (y * y - x * x) * scale) // 1, scale)
        x *= 2
    return 32 + 330 * y


assert iterate(F("1.11014999"), True) < target < iterate(F("1.11015"), False)
print("PASS slope comparison")

# Round downward at every internal node on a fixed integer grid.
D = 10**24
y = [0, int((target - 32) / 330 * D)]
assert y[1] * 66 >= D * 67
for n in range(2, 264):
    y.append(
        min(
            (y[i] * y[n - i] * 4356 - i * (n - i) * D**2) // (4356 * D)
            for i in range(1, n // 2 + 1)
        )
    )
    x = F(n, 66)
    z = F(y[n], D)
    assert z >= 1 + x
    if 43 <= n < 99:
        t = z - 1 - x
        a, b = 1 - t, t * (1 + t) / x
        assert a > 0 and b > 0 and 4 * a * b > (2 - a - b) ** 2
    if n >= 99:
        assert z > 2 * x
    if n >= 116:
        assert z >= 1 + F(n, 44)
print("PASS all splits through 263 and cover from 116")
