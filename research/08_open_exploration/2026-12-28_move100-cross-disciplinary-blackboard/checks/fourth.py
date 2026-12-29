"""Exact fourth-order witness. Use --family on Wick for all reflected triangles."""

import sys
from fractions import Fraction

if not __debug__:
    raise RuntimeError("Assertions required")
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
U = np.array(list(product(range(-2, 3), repeat=3)))


def triangle(H):
    W = np.zeros(len(Q), int)
    for t in U @ H:
        W[((S + t) % 7) @ idx] += 1
    L = Q[(W == 0) | (Q @ idx == 0)]
    L = L[L @ idx <= (-L % 7) @ idx]
    E = D0[(np.abs((D0 @ H.T + 3) % 7 - 3) <= 1).all(axis=1)]
    E = E[E @ idx <= (-E % 7) @ idx]
    if W[0] > 1:
        return None, None
    return E, L


def reps(Z):
    R = Z[:, [0, 1, 4, 5, 2, 3]]
    return Z[(Z @ idx <= R @ idx) & (Z @ idx <= (-R % 7) @ idx)]


from collections import Counter


def gen():
    for p in product(range(4), repeat=2):
        if not any(p):
            continue
        for q in product(range(4), repeat=2):
            if not any(q):
                continue
            for c, d0 in product(range(4), repeat=2):
                if not (c or d0):
                    continue
                for b in sorted({d0, -d0}):
                    for t in (1, -1):
                        yield np.array(
                            [p + q + (0, 0), p + (0, 0) + q, (0, 0, c, b, t * c, t * b)]
                        )


def cos_bounds(unit, v):
    def poly(z):
        return 8 * z**3 + 4 * unit * z**2 - 4 * unit**2 * z - unit**3

    assert v[0] == unit and v[1] > v[2] + 4 > v[3] + 8 and v[4:] == v[3:0:-1]
    assert all(poly(x - 2) * poly(x + 2) < 0 for x in v[1:4])


scale = 10**14
v = [
    scale,
    62348980185873,
    -22252093395631,
    -90096886790241,
    -90096886790241,
    -22252093395631,
    62348980185873,
]
cos_bounds(scale, v)


def origin(j):
    u = Fraction(j, scale)
    T = 7 * u / (1 + u)
    return (T**4 / 343) ** 3


P = 10**12
p = 44066796650
assert p - 1 < origin(-v[3] - 2) * P < origin(-v[3] + 2) * P < p + 1
small = [
    1000000000,
    623489802,
    -222520934,
    -900968868,
    -900968868,
    -222520934,
    623489802,
]
cos_bounds(10**9, small)


def strict(y, R, V):
    r = np.array(small, dtype=np.int64)
    norm = sum(abs(int(x)) for x in y)
    return norm < 5 * 10**8 and min(y @ (r[R] + r[V])) > 4 * norm


def witness():
    H = np.array([[1, 1, 2, 2, 0, 0], [1, 1, 0, 0, 2, 2], [0, 0, 1, -3, 1, -3]])
    E, L = triangle(H)
    E, L = reps(E), reps(L)
    assert len(L) == 8651 and len(E) == 261 and not L[0].any()
    B = E[(E != 0).sum(axis=1) <= 3]
    I = [
        1,
        145,
        483,
        1228,
        1229,
        1232,
        1233,
        1562,
        1811,
        2135,
        2159,
        2160,
        2459,
        2824,
        2897,
        2969,
        3181,
        3657,
        3686,
        3691,
        3702,
        4300,
        4548,
        4589,
        4929,
        5075,
        5421,
        5677,
        5707,
        5751,
        6064,
        6142,
        7289,
        7382,
        7383,
        7398,
        7412,
        7419,
        7633,
        7927,
        8234,
        8375,
        8392,
    ]
    n = len(I)
    assert n == len(B) == 43 and min(I) > 0 and len(set(I)) == n and max(I) < len(L)
    R = B @ L[I].T % 7
    V = B @ L[I][:, [0, 1, 4, 5, 2, 3]].T % 7
    unit = 10**11
    proposal = np.linalg.inv((co[R] + co[V]) / 2)
    Y = np.array(
        [[int(x) for x in row] for row in np.rint(proposal * unit)], dtype=object
    )
    vals = np.array(v, dtype=object)
    N = vals[R] + vals[V]
    den = 2 * scale * unit
    a = abs(Y).sum(axis=1)
    e = max(abs(Y @ N - den * np.eye(n, dtype=object)).sum(axis=1) + 4 * n * a)
    assert e < den
    # B matrix has normalization first. Nonzero target residual is -origin.
    z = P * Y[:, 0] - p * Y.sum(axis=1)
    assert min(z - a) * (den - e) > e * max(abs(z) + a)
    B = E[(E != 0).sum(axis=1) <= 4]
    y = np.array(
        [
            36228,
            3679,
            1210,
            -18,
            -2756,
            240,
            2146,
            1259,
            1298,
            255,
            -289,
            -30209,
            17960,
            3457,
            1900,
            19366,
            6895,
            -2081,
            1864,
            -24778,
            -2231,
            4264,
            -1578,
            4300,
            -2943,
            -111,
            506,
            300,
            -1632,
            4152,
            -9833,
            1758,
            7522,
            -279,
            -7154,
            -1260,
            2567,
            1927,
            424,
            -1422,
            3380,
            -194,
            -13405,
            48,
            3250,
            2171,
            13808,
            -141,
            8618,
            374,
            -2298,
            4579,
            22,
            -5899,
            860,
            268,
            1609,
            -5057,
            -358,
            1183,
            -886,
            852,
            -24258,
            717,
            20028,
            -5539,
            -64,
            7053,
            -3148,
            -58,
            -4220,
            -3069,
            4612,
            -2704,
            2316,
            -2649,
            -7516,
            4302,
            -9825,
            12176,
            -12115,
            5702,
            -29038,
            1796,
            22344,
            11292,
            4900,
            -9792,
            6439,
            -8597,
            -14803,
            3764,
            -6619,
            13241,
            -17586,
            14693,
            -27432,
            24339,
            16511,
            5124,
            -6530,
            -1521,
            700,
            -504,
            2072,
            -2004,
            -2216,
            7398,
            2129,
            -6147,
            1243,
            26,
            1113,
            2863,
            1923,
            4813,
            1302,
            -18358,
            931,
            12145,
            4576,
            902,
            -5458,
            4434,
            -4815,
            -6480,
            -8571,
            12716,
            -3897,
            -7835,
            6873,
        ],
        dtype=np.int64,
    )
    assert len(y) == len(B) - 1 == 131
    for start in range(0, len(L), 256):
        block = L[start : start + 256]
        assert strict(
            y, B[1:] @ block.T % 7, B[1:] @ block[:, [0, 1, 4, 5, 2, 3]].T % 7
        )
    print(
        "3-coordinate law at required origin and strict 4-coordinate separator verified"
    )


witness()
if __name__ == "__main__" and "--family" not in sys.argv:
    sys.exit(0)
if __name__ == "__main__":
    from scipy.optimize import linprog


    def low(E, L, dim):
        L = reps(L)
        E = reps(E[(E != 0).sum(axis=1) <= dim])
        if len(E) < 2:
            return False
        R = E[1:] @ L.T % 7
        V = E[1:] @ L[:, [0, 1, 4, 5, 2, 3]].T % 7
        M = co[R] + co[V]
        z = linprog(
            np.zeros(len(M)),
            A_ub=-M.T,
            b_ub=-np.ones(len(L)),
            bounds=(None, None),
            method="highs-ipm",
        )
        if not z.success:
            return False
        return strict(np.rint(z.x * 10000).astype(np.int64), R, V)


    c = Counter()
    for H in gen():
        V = U @ H % 7
        W = V[:, ::2] * 7 + V[:, 1::2]
        if np.isin(W, [7 * a + b for a, b in A]).all(axis=1).sum() > 1:
            c[0] += 1
            continue
        E, L = triangle(H)
        for dim in (3, 4):
            if low(E, L, dim):
                c[dim] += 1
                break
        else:
            raise AssertionError(H)
    print(c)
    assert c[0] == 11991 and c[3] + c[4] == 159
