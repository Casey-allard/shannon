"""Check mobility constants and local behavior, with the phase_lift.py seed argument."""

import sys
from fractions import Fraction as F
from pathlib import Path

from phase_lift import W

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "scripts"))
from calibration_suite import c5_nonlinear_keyed_flat_4d

assert sum(2 * F(1, 3) ** i / i for i in range(1, 12, 2)) > F(69314, 100000)
rho = F(15422, 69314)
assert rho < F(2225, 10000)
assert 1 - 2 / F(32588, 10000) - rho > F(1637, 10000)


def audit(code, q):
    mobile = locked = single = both = 0
    for x in code:
        for i in range(len(x)):

            def rest(y, i=i):
                return y[:i] + y[i + 1 :]

            def close(a, b):
                return all(
                    (u - v) % q in (0, 1, q - 1) for u, v in zip(a, b, strict=True)
                )

            others = [y for y in code if y != x and close(rest(x), rest(y))]
            free = [
                a
                for a in (-1, 1)
                if all((x[i] + a - y[i]) % q not in (0, 1, q - 1) for y in others)
            ]
            assert all((x[i] - y[i]) % q not in (0, 1, q - 1) for y in others)
            assert len(free) <= 1
            assert free == [
                a for a in (-1, 1) if all((y[i] - x[i] - 2 * a) % q for y in others)
            ]
            fresh = all(rest(y) != rest(x) for y in others)
            mobile += len(free)
            locked += not free
            single += fresh
            both += fresh and not free
    print(q, len(code), mobile, locked, single, both)
    return mobile, locked, single, both


assert audit(c5_nonlinear_keyed_flat_4d(), 5) == (0, 100, 100, 100)
assert audit(
    [
        tuple(map(int, x))
        for x in ["02", "10", "14", "22", "34", "36", "41", "53", "55", "60"]
    ],
    7,
) == (4, 16, 8, 7)
assert audit([tuple(x // 7**j % 7 for j in range(5)) for x in W], 7) == (
    0,
    1835,
    1795,
    1795,
)
