"""Exact local and spectral tests for sparse joint encoders. --triangles on Wick."""

import sys
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
from itertools import product
import numpy as np

F = range(7)


def d(x):
    return min(x % 7, -x % 7)


D = [(a, b) for a, b in product(F, repeat=2) if d(a) <= 2 and d(a) + d(b) <= 3]
A = [(r, s) for r, s in product(F, repeat=2) if max(map(d, (s, r + s, r - s))) <= 2]
S = np.array([sum(t, ()) for t in product(A, repeat=3)])
D0 = np.array([sum(t, ()) for t in product(D, repeat=3)])
Q = np.array(list(product(F, repeat=6)))
idx = 7 ** np.arange(5, -1, -1)
co = np.cos(2 * np.pi * np.arange(7) / 7)

if not __debug__:
    raise RuntimeError("Assertions required")


def cosine_bounds(scale, values):
    def poly(x):
        return 8 * x**3 + 4 * scale * x**2 - 4 * scale**2 * x - scale**3

    assert values[0] == scale and values[1] > values[2] + 4 > values[3] + 8
    assert tuple(values[4:]) == tuple(values[3:0:-1])
    for v in values[1:4]:
        assert poly(v - 2) * poly(v + 2) < 0


def private(ws):
    owners = [
        [i for i, (r, s) in enumerate(ws) if d(a * r + b * s) >= 2]
        for a, b in D[1:]
        if (a, b) < (-a % 7, -b % 7)
    ]
    if not all(owners):
        return -1
    return len({s[0] for s in owners if len(s) == 1})


def local():
    slopes = [(a, b) for a, b in product(F, F) if (a, b) < (-a % 7, -b % 7)]
    assert len(slopes) == 24 and len(D) == 23
    for n, expected in enumerate(
        ({-1: 24}, {-1: 288, 2: 12}, {-1: 1684, 1: 42, 2: 228, 3: 646}), 1
    ):
        assert (
            Counter(private(ws) for ws in combinations_with_replacement(slopes, n))
            == expected
        )
    assert all(min(d(x + y), d(x - y)) <= 1 for x, y in product((2, 3), repeat=2))
    classes = {0: 0, 2: 1, 3: 1, 4: -1, 5: -1}

    def line(w):
        a, b = w
        return (1, b * pow(a, -1, 7) % 7) if a else (0, 1)

    def split(forms):
        axes = sorted(set(map(line, forms)))
        port = [axes.index(line(w)) for w in forms]
        possible = set()
        for a, b in D:
            values = [(a * r + b * s) % 7 for r, s in forms]
            if all(x in classes for x in values):
                possible.add(tuple(classes[x] for x in values))
        for signs in product((1, -1), repeat=len(forms)):
            if all(
                tuple(s * t[j] for s, j in zip(signs, port)) in possible
                for t in product((-1, 0, 1), repeat=2)
            ):
                return True
        return False

    from itertools import combinations

    for n, expected in [(2, (12, 12)), (3, (273, 70)), (4, (343, 13))]:
        results = [
            split(ws)
            for ws in combinations(slopes, n)
            if len(set(map(line, ws))) == 2 and private(ws) >= 0
        ]
        print(n, len(results), sum(results))
        assert (len(results), sum(results)) == expected
    for n, total, passed in [(3, 892, 892), (4, 8367, 8225)]:
        good = [
            any(all(d(a * r + b * s) != 1 for r, s in ws) for a, b in D[1:])
            for ws in combinations(slopes, n)
            if private(ws) >= 0
        ]
        assert (len(good), sum(good)) == (total, passed)
    assert private([(0, 2), (2, 1)]) == 2
    from fractions import Fraction

    w = Fraction(1246979603, 10**9)
    assert w**3 + w**2 - 2 * w - 1 < 0 and w > 1
    a = w * w + w - 1
    assert 7 * a / (a + 2) > Fraction(331766, 100000)
    assert 331766**24339 > 7**15000 * 100000**24339
    rho = Fraction(18678, 10000)
    for L, lower in ((7, Fraction(54, 100000)), (13, Fraction(24, 10000))):
        assert ((4 * L + 2) - (2 * L + 2) * rho) / (2 * L * (2 * L + 1)) > lower
    print("Private incidences, signed pairs and cycle thresholds verified")


def elimination():
    slopes = [(a, b) for a, b in product(F, F) if (a, b) < (-a % 7, -b % 7)]

    def evaluate(w, v):
        return sum(i * j for i, j in zip(w, v)) % 7

    def leaf(w):
        return tuple(i for i in [1, 2] if tuple(i * x % 7 for x in w) in A)

    assert Counter(map(leaf, slopes)) == {(): 10, (1,): 6, (2,): 6, (1, 2): 2}
    J = (-1, 0, 1)
    for ws in combinations_with_replacement(slopes, 2):
        if private(ws) >= 0:
            assert (
                len(
                    {
                        tuple((s * b + j) % 7 for (r, s), j in zip(ws, t))
                        for b in F
                        for t in product(J, repeat=2)
                    }
                )
                == 49
            )
    tests = list(product(J, repeat=3))
    totals = Counter()
    for ws in combinations_with_replacement(slopes, 3):
        assert any(
            tuple(evaluate(row, t) for row in zip(*ws)) in A for t in tests if any(t)
        )
        if private(ws) < 0:
            continue
        offsets = {
            tuple((x + j) % 7 for x, j in zip(row, t))
            for row in [tuple(evaluate(w, v) for w in ws) for v in D]
            for t in tests
        }
        totals[not any(leaf(w) for w in ws), len(offsets) == 343] += 1
    assert totals == {(True, False): 70, (False, True): 92, (False, False): 754}
    assert private([(3, 1), (3, 6), (2, 2)]) >= 0
    print(
        "Leaf classes, all triple sums, degree-two extensions and 92 full triple covers verified"
    )


def screen(H):
    U = np.array(list(product(range(-2, 3), repeat=len(H))))
    W = np.zeros(len(Q), int)
    for t in U @ H:
        W[((S + t) % 7) @ idx] += 1
    if W[0] > 1:
        return None, None
    assert W[0] == 1
    L = Q[(W == 0) | (Q @ idx == 0)]
    L = L[L @ idx <= (-L % 7) @ idx]
    E = D0[(np.abs((D0 @ H.T + 3) % 7 - 3) <= 1).all(axis=1)]
    E = E[E @ idx <= (-E % 7) @ idx]
    return E, L


def orbit(Z):
    for s in (1, -1):
        M = Z.copy()
        M[:, 0] *= s
        yield M % 7
        yield M[:, [0, 1, 4, 5, 2, 3]] % 7


def reps(Z):
    return Z[
        np.logical_and.reduce(
            [Z @ idx <= (z * s % 7) @ idx for z in orbit(Z) for s in [1, -1]]
        )
    ]


def star():
    H = np.array([(0, 2, 1, 2, 0, 0), (0, 2, 0, 0, 1, 2)])
    E, L = screen(H)
    E, L = reps(E), reps(L)
    basis = list(
        map(int, Path(__file__).with_name("star_basis.txt").read_text().split())
    )
    n = len(E)
    assert n == len(basis) == 417 and len(L) == 6461 and basis[0] == 0
    assert len(set(basis)) == n and min(basis) == 0 and max(basis) < len(L)
    positive_basis(E, list(orbit(L[basis])))
    print("Overlapping star verified with 417 positive orbit masses")


def positive_basis(E, images):
    n = len(E)
    R = [E @ z.T % 7 for z in images]
    M = sum(co[r] for r in R) / len(images)
    unit = 10**11
    B = np.array(
        [[int(y) for y in row] for row in np.rint(np.linalg.inv(M) * unit)],
        dtype=object,
    )
    scale = 10**14
    vals = [
        scale,
        62348980185873,
        -22252093395631,
        -90096886790241,
        -90096886790241,
        -22252093395631,
        62348980185873,
    ]
    cosine_bounds(scale, vals)
    N = sum(np.array(vals, dtype=object)[r] for r in R)
    denom = unit * len(images) * scale
    e = max(
        abs(B @ N - denom * np.eye(n, dtype=object)).sum(axis=1)
        + 2 * len(images) * n * abs(B).sum(axis=1)
    )
    col = B[:, 0]
    assert e < denom and min(col) * (denom - e) > e * max(abs(col))


def independent_star():
    # Swap the leaves and reflect the second axis of the center.
    def swap(x):
        return x[:, [0, 1, 4, 5, 2, 3]] * [1, -1, 1, 1, 1, 1] % 7

    def canonical(x):
        y = swap(x)
        return x[(x @ idx <= y @ idx) & (x @ idx <= (-y % 7) @ idx)]

    H = np.array([(2, 2, 2, 2, 0, 0), (2, -2, 0, 0, 2, 2)])
    E, L = map(canonical, screen(H))
    basis = list(
        map(int, Path(__file__).with_name("independent_basis.txt").read_text().split())
    )
    assert len(E) == len(set(basis)) == len(basis) == 590 and len(L) == 16622
    assert min(basis) == 0 and max(basis) < len(L)
    positive_basis(E, [L[basis], swap(L[basis])])
    print("Independent center forms preserve theta with 590 positive masses")


local()
elimination()
star()
if "--independent" in sys.argv:
    independent_star()
if "--triangles" not in sys.argv:
    sys.exit(0)
from scipy.optimize import linprog


def cyclic_reps(Z):
    return Z[
        np.logical_and.reduce(
            [
                Z @ idx <= (np.roll(Z, t, axis=1) * s % 7) @ idx
                for t in [2, 4]
                for s in [1, -1]
            ]
        )
    ]


def moments(E, L):
    return sum(co[E @ np.roll(L, t, axis=1).T % 7] for t in [0, 2, 4]) / 3


def check(H):
    E, L = screen(H)
    if E is None:
        return "zero"
    E, L = cyclic_reps(E), cyclic_reps(L)
    M = moments(E[1:], L)
    z = linprog(
        np.zeros(len(M)),
        A_ub=-M.T,
        b_ub=-np.ones(len(L)),
        bounds=(None, None),
        method="highs-ds",
    )
    if not z.success:
        return ("FAIL", len(E), len(L))
    y = np.rint(z.x * 10000).astype(np.int64)
    r = np.array(
        [
            1000000000,
            623489802,
            -222520934,
            -900968868,
            -900968868,
            -222520934,
            623489802,
        ],
        dtype=np.int64,
    )
    cosine_bounds(10**9, r.tolist())
    norm = sum(abs(int(x)) for x in y)
    if 3 * norm >= 10**9:
        return ("HUGE", norm)
    N = sum(r[E[1:] @ np.roll(L, t, axis=1).T % 7] for t in [0, 2, 4])
    if min(y @ N) <= 6 * norm:
        return ("MARGIN", norm)
    return "strict"


c = Counter()
for (a, b), (x, y) in combinations_with_replacement(
    list(product(range(4), repeat=2))[1:], 2
):
    for u, v in sorted(set(product((x, -x), (y, -y)))):
        r = check(np.array([np.roll((a, b, u, v, 0, 0), 2 * i) for i in range(3)]))
        c[r] += 1
        if isinstance(r, tuple):
            print(a, b, u, v, r, flush=True)
print(c)
assert c == {"zero": 319, "strict": 101}
