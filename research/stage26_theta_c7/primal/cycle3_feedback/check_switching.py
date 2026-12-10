"""Check the reflected root and an all-period invariant for six catalysts."""

import itertools
import json
import runpy
from pathlib import Path


HERE = Path(__file__).resolve().parent
helpers = runpy.run_path(str(HERE / "check_irregular.py"))
close = helpers["close"]
matrix = helpers["matrix"]
certificate = json.loads((HERE / "switch_certificate.json").read_text())
archive = json.loads(helpers["ARCHIVE"].read_text())
repair = json.loads((HERE / "deterministic47.json").read_text())
representatives = certificate["representatives"]
permutations = [tuple((s * i + t) % 5 for i in range(5))
                for s in (1, -1) for t in range(5)]
vertices = sorted({tuple(v[i] for i in perm)
                   for v in representatives for perm in permutations})
assert len(vertices) == 186 and min(map(min, vertices)) > 0
r = certificate["numerator"]
d = certificate["denominator"]
scale = certificate["weight_denominator"]
assert (r, d, scale) == (10301, 1000, 10**9)
mixtures = iter(certificate["mixtures"])


def physically_independent(rows):
    for (i, w, j), (a, other, b) in itertools.combinations(rows, 2):
        if ((i - a) % 5 in (0, 2, 3) and close(w // 7, other // 7, 7)
                and close(w % 7, other % 7, 7) and close(j, b, 5)):
            return False
    return True


def images(m, v):
    return [sum(m[5 * i + j] * v[j] for j in range(5)) for i in range(5)]


for source in (archive["max_card_edges"], archive["best_rho_edges"], repair):
    for transpose in (False, True):
        rows = [(2 * j % 5, w, 2 * i % 5) if transpose else (i, w, j)
                for i, w, j in source]
        assert physically_independent(rows)
        m = matrix(rows)
        for v in vertices:
            weights = next(mixtures)
            assert all(0 <= i < len(vertices) and k >= 0 for i, k in weights)
            assert sum(k for _, k in weights) <= scale
            av = images(m, v)
            for h in range(5):
                domination = sum(k * vertices[i][h] for i, k in weights)
                assert d * scale * av[h] <= r * domination
assert next(mixtures, None) is None

reflected = [(i, w, (3 - j) % 5) for i, w, j in archive["best_rho_edges"]]
assert physically_independent(reflected)
m = matrix(reflected)
lower = 10295652798537
assert helpers["leading_minors"](m, lower)[-1] < 0
assert helpers["upper"](m, lower + 1)
print("47 reflected arcs, Perron root in (10.295652798537, 10.295652798538)")
print("186 positive vertices, 1116 integer invariant checks")
print("all switching products have joint spectral radius at most 10301/1000")
