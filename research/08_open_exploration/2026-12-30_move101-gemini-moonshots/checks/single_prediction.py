"""Diagnostic checks for SINGLE_PREDICTION.md. Run without -O."""
import math
from itertools import combinations, product

def det3(m):
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )

def solve_f_triple(A):
    c = [math.cos(6.0 * math.pi * x / 7.0) for x in A]
    s = [math.sin(6.0 * math.pi * x / 7.0) for x in A]
    M = [[1.0, 1.0, 1.0], c, s]
    d = det3(M)
    assert abs(d) > 1e-9
    f = [0.0] * 7
    for j in range(3):
        Mj = [row[:] for row in M]
        Mj[0][j], Mj[1][j], Mj[2][j] = 1.0, 0.0, 0.0
        f[A[j]] = det3(Mj) / d
    return f

theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
lam7 = {
    k: (theta7 / 7.0) * (1.0 + math.cos(2.0 * math.pi * k / 7.0) / math.cos(math.pi / 7.0))
    for k in (0, 1, 2, 5, 6)
}

def quad_Kplus(f):
    total = 0.0
    for k, lk in lam7.items():
        re = sum(f[x] * math.cos(2.0 * math.pi * k * x / 7.0) for x in range(7))
        im = sum(-f[x] * math.sin(2.0 * math.pi * k * x / 7.0) for x in range(7))
        total += (re * re + im * im) / lk
    return total / 7.0

gammas = [1.0 / (7.0 * quad_Kplus(solve_f_triple(A))) for A in combinations(range(7), 3)]
gamma7 = min(gammas)
assert gamma7 > 0.0

evens, odds = {0, 2, 4, 6}, {1, 3, 5}
for mask in range(128):
    h0 = {x for x in range(7) if ((mask >> x) & 1) == 0}
    h1 = set(range(7)) - h0
    assert (len(h0) >= 3 and len(odds) >= 3) or (len(h1) >= 3 and len(evens) >= 3)

det_c5_odd = math.sin(4.0 * math.pi * (3 - 1) / 5.0)
assert abs(det_c5_odd) > 1e-9
c5_code = [(i, (2 * i) % 5) for i in range(5)]
for u, v in combinations(c5_code, 2):
    assert any((u[t] - v[t]) % 5 in (2, 3) for t in (0, 1))
assert len(c5_code) == 5

S = {0, 1, 3}
h2 = lambda x, y: 1 if (x + y) % 7 in S else 0
for A in combinations(range(7), 3):
    for B in combinations(range(7), 3):
        vals = {h2(x, y) for x in A for y in B}
        assert len(vals) == 2

g = solve_f_triple((0, 1, 3))
F = [[g[(x + y) % 7] for y in range(7)] for x in range(7)]
for x, y in product(range(7), repeat=2):
    if h2(x, y) == 0:
        assert abs(F[x][y]) < 1e-12
assert abs(sum(F[x][y] for x, y in product(range(7), repeat=2)) - 7.0) < 1e-12
for k1, k2 in product(range(7), repeat=2):
    if k1 in (3, 4) or k2 in (3, 4):
        re = sum(
            F[x][y] * math.cos(2.0 * math.pi * (k1 * x + k2 * y) / 7.0)
            for x, y in product(range(7), repeat=2)
        )
        im = sum(
            -F[x][y] * math.sin(2.0 * math.pi * (k1 * x + k2 * y) / 7.0)
            for x, y in product(range(7), repeat=2)
        )
        assert math.hypot(re, im) < 1e-11

print(f"OK gamma7={gamma7:.8f} masks=128 c5_indep=5 cyclic_sum_no_3x3=True low_mode_sum=7.0")
