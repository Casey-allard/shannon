"""All affine triangles. Run with --all on Wick."""

import sys
from fractions import Fraction
from pathlib import Path
import subprocess, tempfile, os
from itertools import product, combinations_with_replacement
from functools import lru_cache
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")
from fourth import A, triangle, p, P, v, scale, co, small
from fifth import H, reverse

types = "0112 0212 0213 0221 0222 0223 0231 0311 0323 0331 0332 1112 1122 1212 1213 1221 1222 1223 1231 1232 1233 1313 1321 1322 1323 1331 1332 1333 2031 2122 2123 2131 2132 2222 2223 2231 2232 2233 2323 2331 2332 2333 3031 3131 3132 3133 3233".split()
centered = [1046098, 669588, -176423, -854871, -854871, -176423, 669588]
for c, r in zip(v, centered):
    for sign in (-1, 1):
        assert (
            abs(
                (Fraction(c + 2 * sign, scale) + Fraction(p + sign, P - p - sign))
                * 10**6
                - r
            )
            < 3
        )


@lru_cache(None)
def variants(t):
    a, b = tuple(map(int, t[:2])), tuple(map(int, t[2:]))
    return sorted({(a, b), (b, a)})


@lru_cache(None)
def local(p, q, i, last):
    out = []
    for a, b in sorted(set(product({q[0], -q[0]}, {q[1], -q[1]}))):
        if (not p[0] and a < 0) or (not p[1] and b < 0):
            continue
        if not last and (a, b) < (0, 0):
            continue
        m = 0
        for j, t in enumerate(product(range(-2, 3), repeat=3)):
            r, s = t[i - 1], t[i]
            if ((r * p[0] + s * a) % 7, (r * p[1] + s * b) % 7) in A:
                m |= 1 << j
        out.append(((a, b), m))
    return out


def stream():
    n = 0
    for t in combinations_with_replacement(types, 3):
        for (a, b), (c, d), (e, f) in product(*(variants(k) for k in t)):
            for (u, x), (v, y), (w, z) in product(
                local(f, a, 0, False), local(b, c, 1, False), local(d, e, 2, True)
            ):
                n += 1
                if x & y & z == 1 << 62:
                    yield (u + b + (0, 0), (0, 0) + v + d, f + (0, 0) + w)
    assert n == 1492010


if "--all" not in sys.argv:
    assert sum(1 for _ in stream()) == 294504
    print("Normalized affine triangle enumeration passed")
    sys.exit(0)

from scipy.optimize import linprog
from mixing import S, D0, L0, index, shifts, separation

cpp = Path(__file__).with_suffix(".cpp").read_text()

with tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"]) as tmp:
    exe = tmp + "/verify"
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            "-march=native",
            "-fopenmp",
            "-x",
            "c++",
            "-",
            "-o",
            exe,
        ],
        input=cpp,
        text=True,
        check=True,
    )
    cases = list(stream())
    assert len(cases) == 294504
    data = (
        " ".join(map(str, centered))
        + "\n"
        + str(len(cases))
        + "\n"
        + "\n".join(" ".join(map(str, sum(h, ()))) for h in cases)
    )
    out = subprocess.run(
        [exe],
        input=data,
        text=True,
        check=True,
        capture_output=True,
        env=dict(os.environ, OMP_NUM_THREADS="32"),
    ).stdout.strip()
    assert len(out) == len(cases) and set(out) <= set("01")
    todo = [h for h, x in zip(cases, out) if x == "0"]
    print("Cases referred to linear programming", len(todo), flush=True)


def fallback(h):
    E, L = triangle(np.array(h))
    E = E[(E != 0).sum(axis=1) <= 4][1:]
    R = E @ L[1:].T % 7
    M = co[R] + p / (P - p)
    z = linprog(
        np.zeros(len(M)),
        A_ub=-M.T,
        b_ub=-np.ones(len(L) - 1),
        bounds=(None, None),
        method="highs-ipm",
    )
    if not z.success:
        return h
    y = np.rint(z.x * 1e5).astype(np.int64)
    norm = sum(abs(int(x)) for x in y)
    if norm > 10**9:
        return h
    # scaled cosine plus odds, within 4 units at 10^9
    odds = round(Fraction(p * 10**9, P - p))
    assert all(abs(Fraction((p + s) * 10**9, P - p - s) - odds) < 2 for s in (-1, 1))
    if min(y @ (np.array(small, dtype=np.int64)[R] + odds)) <= 4 * norm:
        return h
    return None


from multiprocessing import get_context

assert todo
if todo:
    with get_context("fork").Pool(24) as pool:
        failed = [x for x in pool.imap_unordered(fallback, todo) if x is not None]
    assert sorted(failed) == sorted([H, reverse]), (len(failed), failed[:2])
for u, v0 in combinations_with_replacement(list(product(range(4), repeat=2))[1:], 2):
    h = u + v0
    if "".join(map(str, h)) in types:
        continue
    if any(tuple(i * x % 7 for x in h) in S for i in (1, 2)):
        continue
    W = np.zeros(2401, bool)
    W[((np.array(list(S))[:, None, :] + shifts * np.array(h)) % 7) @ index] = True
    E = D0[np.abs((D0 @ h + 3) % 7 - 3) <= 1]
    L = np.vstack((L0[:1], L0[~W[L0 @ index]]))
    assert separation(E, L), h
print("All omitted single edges strictly excluded", flush=True)

print("All affine triangles strictly excluded")
