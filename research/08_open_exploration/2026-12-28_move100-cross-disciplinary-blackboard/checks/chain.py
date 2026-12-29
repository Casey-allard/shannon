"""Integer verification of a downward convex invariant for CONTRACT chains."""

import runpy
from itertools import pairwise, product
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")
root = Path(__file__).parent
scale = runpy.run_path(str(root / "scale.py"))
contract = runpy.run_path(str(root / "contract.py"))
rows = contract["rows"]
D = 10**7
points = [
    (0, D),
    (779712, 9133023),
    (1865812, 7879305),
    (2677064, 6895440),
    (3292256, 6100020),
    (3761207, 5441717),
    (4117431, 4886152),
    (4384031, 4409892),
    (4577985, 3995844),
    (4711558, 3632203),
    (4758194, 3450998),
    (5000000, 2500000),
]
for n in range(1, 116):
    a, b, d = n * scale["D"] * D, 66 * scale["D"] * D, 66 * scale["y"][n]
    assert any(
        i * d <= a <= j * d and (j - i) * (b - k * d) <= (l - k) * (a - i * d)
        for (i, k), (j, l) in pairwise(points)
    )
B = [(a, a, b, b, a) for a, b in points]
V = sorted({v[i:] + v[:i] for v in B for i in range(5)})
raw, simplices, ids = (root.parent / "data/chain.txt").read_text().strip().split("\n\n")


def parse(s):
    return [tuple(map(int, row.split())) for row in s.splitlines()]


U = parse(raw)
assert len(U) == 112 and all(len(u) == 5 and min(u) >= 0 for u in U)
for u, v in product(U, repeat=2):
    for k in range(5):
        assert sum(u[i] * v[(2 * i + k) % 5] for i in range(5)) <= D**2


def det(A):
    if not A:
        return 1
    return sum(
        (-1) ** i * x * det([r[:i] + r[i + 1 :] for r in A[1:]])
        for i, x in enumerate(A[0])
        if x
    )


def basis(f):
    assert len(f) == 5 and min(f) >= 0 and max(f) < len(U) + 5
    A = [
        U[i] if i < len(U) else tuple(-D * int(i - len(U) == j) for j in range(5))
        for i in f
    ]
    d = det(A)
    assert d
    C = [
        [
            (-1) ** (i + j) * det([r[:j] + r[j + 1 :] for r in A[:i] + A[i + 1 :]])
            for j in range(5)
        ]
        for i in range(5)
    ]
    return f, d, C, A


def tests():
    for v in V:
        yield [x * D**2 for x in v]
    for b, c, u in product(B, B, U):
        out = [0] * 5
        for i, j, k, l in rows:
            out[3 * int(l) % 5] += (
                u[int(i)] * (D if j == "*" else b[int(j)]) * c[int(k)]
            )
        yield out


bases = list(map(basis, parse(simplices)))
count = 0
for w, idx in zip(tests(), map(int, ids.split()), strict=True):
    f, d, C, A = bases[idx]
    weights = [sum(a * b for a, b in zip(w, row, strict=True)) for row in C]
    assert all(x * d >= 0 for x in weights)
    for j in range(5):
        assert sum(x * r[j] for x, r in zip(weights, A, strict=True)) == d * w[j]
    assert (
        abs(sum(x for x, i in zip(weights, f, strict=True) if i < len(U)))
        <= abs(d) * D**2
    )
    count += 1
print("PASS", count, "containments,", len(U) ** 2 * 5, "terminal tests")
