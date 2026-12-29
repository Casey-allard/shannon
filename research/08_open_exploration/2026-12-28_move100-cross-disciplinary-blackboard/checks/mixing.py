"""One and two affine outputs on the same pair. Use --pairs on Wick."""

import sys
from itertools import product, combinations_with_replacement
import numpy as np

F = range(7)


def d(x):
    return min(x % 7, -x % 7)


D = [(a, b) for a, b in product(F, repeat=2) if d(a) <= 2 and d(a) + d(b) <= 3]
A = [(r, s) for r, s in product(F, repeat=2) if max(map(d, (s, r + s, r - s))) <= 2]
S = set(x + y for x, y in product(A, A))


def half(x):
    return x <= tuple(-y % 7 for y in x)


Q = [v for v in product(F, repeat=4) if half(v)]
co = np.cos(2 * np.pi * np.arange(7) / 7)


index = np.array([343, 49, 7, 1])
shifts = np.arange(-2, 3)[:, None]

D0 = np.array([x + y for x, y in product(D, D) if half(x + y)])
L0 = np.array(Q)

if not __debug__:
    raise RuntimeError("Assertions required")


def cosine_bounds(scale, values):
    # Each bracket contains the corresponding root of 8x^3+4x^2-4x-1.
    def poly(x):
        return 8 * x**3 + 4 * scale * x**2 - 4 * scale**2 * x - scale**3

    assert values[0] == scale and values[1] > values[2] + 4 > values[3] + 8
    assert tuple(values[4:]) == tuple(values[3:0:-1])
    for v in values[1:4]:
        assert poly(v - 2) * poly(v + 2) < 0


def prefix(h, basis, size):
    shifts0 = {
        tuple((x + i * y) % 7 for x, y in zip(s, h)) for i in range(-2, 3) for s in S
    }
    assert all(tuple(i * x % 7 for x in h) not in S for i in (1, 2))
    L = [q for q in Q if not any(q) or q not in shifts0]
    E = D0[np.abs((D0 @ h + 3) % 7 - 3) <= 1]
    assert len(E) == len(basis) and len(L) == size
    R = E @ np.array([L[i] for i in basis]).T % 7
    # Only the proposal for the inverse uses floating point.
    unit = 10**10
    B = np.rint(np.linalg.inv(co[R]) * unit).astype(object)
    B = np.array([[int(y) for y in row] for row in B], dtype=object)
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
    M = np.array(vals, dtype=object)[R]
    n = len(E)
    error = abs(B @ M - unit * scale * np.eye(n, dtype=object)).sum(
        axis=1
    ) + 2 * n * abs(B).sum(axis=1)
    e = max(error)
    assert e < unit * scale
    col = B[:, 0]
    assert min(col) * (unit * scale - e) > e * max(abs(col))
    print(len(E), "positive spectral weights certified")
    return E


h = (0, 1, 1, 2)
E = prefix(
    h,
    [
        0,
        1,
        3,
        15,
        20,
        22,
        24,
        29,
        30,
        43,
        45,
        49,
        57,
        63,
        64,
        71,
        76,
        77,
        79,
        97,
        104,
        105,
        127,
        128,
        129,
        137,
        150,
        152,
        157,
        159,
        164,
        165,
        168,
        169,
        175,
        185,
        194,
        195,
        200,
        202,
        204,
        206,
        210,
        213,
        216,
        219,
        229,
        237,
        239,
        243,
        260,
        263,
        278,
        282,
        289,
        292,
        293,
        305,
        307,
        314,
        315,
        318,
        342,
        345,
        353,
        359,
        371,
        372,
        375,
        377,
        389,
        392,
        402,
        405,
        418,
        436,
        442,
        444,
        451,
        464,
        471,
        477,
        485,
        496,
        503,
        506,
        513,
        516,
        517,
        520,
        525,
        527,
        530,
        542,
        548,
        549,
        554,
        555,
        559,
        568,
        571,
        582,
        584,
        594,
        600,
        606,
        608,
        621,
        624,
    ],
    627,
)
assert (1, 2) in D and sum(x * y for x, y in zip(h, (1, 2, 1, 2))) % 7 == 0
suffix = [(0, 0, 2, -1), (2, -1, 0, 0), (0, 2, 0, 0)]
assert all(any(d(sum(a * b for a, b in zip(v, g))) >= 2 for g in suffix) for v in E[1:])
prefix(
    (0, 2, 2, 1),
    [
        0,
        1,
        3,
        4,
        8,
        9,
        10,
        15,
        17,
        19,
        20,
        21,
        25,
        30,
        34,
        36,
        38,
        39,
        42,
        46,
        49,
        55,
        59,
        60,
        66,
        73,
        81,
        84,
        85,
        93,
        98,
        101,
        105,
        111,
        119,
        131,
        133,
        134,
        136,
        138,
        147,
        148,
        156,
        165,
        167,
        182,
        187,
        188,
        190,
        199,
        202,
        204,
        209,
        212,
        215,
        232,
        248,
        251,
        262,
        297,
        300,
        317,
        318,
        325,
        328,
        334,
        343,
        345,
        354,
        355,
        356,
        363,
        364,
        372,
        382,
        393,
        398,
        402,
        403,
        404,
        407,
        416,
        423,
        428,
        432,
        433,
        439,
        458,
        459,
        460,
        462,
        465,
        470,
        474,
        477,
        478,
        480,
        482,
        486,
        488,
        499,
        510,
        532,
        536,
        541,
        542,
        546,
        551,
        563,
        574,
        577,
        582,
        584,
        587,
        595,
    ],
    601,
)
assert (0, 2) in D and d(2 * 2 + 2) == 1
assert all(max(d(2 * b), d(2 * a + b)) >= 2 for a, b in D[1:])
print("Completion and tournament checks passed")
if __name__ == "__main__" and "--pairs" not in sys.argv:
    sys.exit(0)
from scipy.optimize import linprog

bounds = [
    1000000000,
    623489802,
    -222520934,
    -900968868,
    -900968868,
    -222520934,
    623489802,
]
cosine_bounds(10**9, bounds)

total = 0


def separation(E, L):
    M = co[E[1:] @ L.T % 7]
    z = linprog(
        np.zeros(len(M)),
        A_ub=-M.T,
        b_ub=-np.ones(len(L)),
        bounds=(None, None),
        method="highs-ds",
    )
    if not z.success:
        return False
    y = np.rint(z.x * 10000).astype(np.int64)
    r = np.array(bounds, dtype=np.int64)
    norm = sum(abs(int(v)) for v in y)
    assert norm < 10**9
    return (y @ r[E[1:] @ L.T % 7]).min() > 2 * norm


if __name__ == "__main__":
    for u, v in combinations_with_replacement(list(product(range(4), repeat=2))[1:], 2):
        h = u + v
        if any(tuple(i * x % 7 for x in h) in S for i in (1, 2)):
            continue
        W = np.zeros(2401, bool)
        W[((np.array(list(S))[:, None, :] + shifts * np.array(h)) % 7) @ index] = True
        E0 = D0[np.abs((D0 @ h + 3) % 7 - 3) <= 1]
        E1 = L0[~W[L0 @ index]]
        for g in E1[~W[(2 * E1 % 7) @ index]]:
            if (
                tuple(
                    t
                    for v0 in sorted([tuple(map(d, g[:2])), tuple(map(d, g[2:]))])
                    for t in v0
                )
                < h
            ):
                continue
            total += 1
            E = E0[np.abs((E0 @ g + 3) % 7 - 3) <= 1]
            L = np.vstack(
                (L0[:1], E1[~W[((E1[:, None, :] + shifts * g) % 7) @ index].any(axis=1)])
            )
            assert separation(E, L), (h, g)
    assert total == 13305
    print("Strict separating certificates verified for", total, "pair representatives")
