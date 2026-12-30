"""Exact cyclic character enumeration and adaptive posterior inequalities."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("enable assertions")


def visible(v, k):
    a = [abs((k*x+3) % 7-3) for x in v]
    s = sum(a)
    return s + (0 if s % 2 else 7-2*max(a)) <= 7


miss = [v for v in product(range(7), repeat=4)
        if not any(visible(v, k) for k in (1, 2, 3))]
assert len(miss) == 336
for v in miss:
    a, b, c, d = sorted(min(x, 7-x) for x in v)
    assert 0 < a == b and c == d
print("336 missing characters, all paired")

r = run_path(str(Path(__file__).with_name("decoder_parity.py")))
F, combine = r["interval"], r["combine"]
R = range(7)
for noise in (False, True):
    rows = {}
    for y, z in product(R, repeat=2):
        a = F(0, y, z)
        b = F(1, y, z) if noise else F(0, -y, -z)
        rows[y, z] = combine(a, b, False), combine(a, b, True)
    for j in range(32):
        mean = sum(max(h[0], Q(j, 32)*s[0]) for s, h in rows.values())/49
        upper = {v: max(h[1], Q(j+1, 32)*s[1]) for v, (s, h) in rows.items()}
        assert max(upper.values()) < 9*mean
        for i in R:
            for line in ([(i, k) for k in R], [(k, i) for k in R],
                         [(k, (k+i) % 7) for k in R]):
                assert sum(upper[v] for v in line) < 21*mean
    print("Adaptive threshold bounds passed", "noise" if noise else "orientation")
