"""Exact upper certificates for the unequal two-input slopes. Run without -O."""
from itertools import combinations, product
from pathlib import Path
import json

Z = range(7)
SCALE = 10**6


def masks():
    for bits in product((0, 1), repeat=7):
        s = [i for i in Z if bits[i]]
        yield min(tuple(sorted((a*i+b) % 7 for i in s))
                  for a in (1, -1) for b in Z)


def verify(mask, weights, t):
    verts = [(x, y, z) for x, y, z in product(Z, repeat=3)
             if ((x + 2*y) % 7 in mask) == (z % 2 == 0)]
    n = len(verts)
    edges = {}
    for i, j in combinations(range(n), 2):
        u, v = verts[i], verts[j]
        if all((a-b) % 7 in (0, 1, 6) for a, b in zip(u, v)):
            x, y, z = u
            a, b, c = v
            left, right = ((x+2*y) % 7, z), ((a+2*b) % 7, c)
            assert left != right
            edges[i, j] = min((left, right, (b-y) % 7),
                              (right, left, (y-b) % 7))
    keys = sorted(set(edges.values()))
    assert len(keys) == len(weights) and len(edges) == 7*len(keys)
    assert all(type(w) is int for w in weights)
    lookup = dict(zip(keys, weights))
    # Store only the upper triangle. The extra factor keeps rounding cheap.
    unit = 10**12
    mat = [[-SCALE*unit]*n for _ in verts]
    for i in range(n):
        mat[i][i] += t*unit
    for (i, j), key in edges.items():
        mat[i][j] += lookup[key]*unit
    for k, row in enumerate(mat):
        pivot = row[k]
        assert pivot > 0, (mask, k)
        # Round each Schur entry down and subtract m I in dimension m.
        # The difference from the true complement is diagonally dominant PSD.
        for i in range(k+1, n):
            a = row[i]
            target = mat[i]
            target[i] -= n-k-1
            for j in range(i, n):
                target[j] += (-a*row[j]) // pivot
    return n, len(edges)


def main():
    certs = json.loads(Path(__file__).with_suffix('.json').read_text())
    assert set(certs) == {''.join(map(str, s)) for s in masks()}
    for key, weights in certs.items():
        bound = 36_380_000 if key == "024" else T_BOUND
        n, edges = verify(tuple(map(int, key)), weights, bound)
        print(key or 'empty', n, edges, 'OK')
    # cos(pi/7) is the largest root of 8x^3-4x^2-4x+1.
    a, b = 90096886, 10**8
    assert 8*a**3 - 4*a*a*b - 4*a*b*b + b**3 < 0
    assert T_BOUND*(a+b)**3 < SCALE*(7*a)**3
    print(len(certs), 'masks up to symmetry, upper', T_BOUND, '/', SCALE)


T_BOUND = 36_465_200
if __name__ == '__main__':
    main()
