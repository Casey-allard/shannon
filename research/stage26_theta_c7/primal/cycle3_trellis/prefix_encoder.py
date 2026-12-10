"""Integer checks for a prefix encoder on the heptagon square."""

from collections import Counter
from functools import cache
from itertools import product
import json
from pathlib import Path
import sys

STAGE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(STAGE / 'dual'))
from verify_record_square_skew import maximum_square_codes, orbit

POINTS = list(product(range(7), repeat=2))
D = [(0, 0), (0, 1), (1, 0), (1, 1), (1, 6)]


def subtract(p, q):
    return ((p[0] - q[0]) % 7, (p[1] - q[1]) % 7)


def negate(p):
    return subtract((0, 0), p)


def sign(p):
    return min(p, negate(p))


CELL_ID = {p: i for i, p in enumerate(sorted({sign(p) for p in POINTS}))}


def bit(p):
    return 1 << CELL_ID[sign(p)]


def images(matrix):
    a, b, c, d = matrix
    return tuple(((a*x + b*y) % 7, (c*x + d*y) % 7) for x, y in D)


RULES = [(matrix, images(matrix)) for matrix in product(range(7), repeat=4)]
SQUARES = {sum(bit(p) for p in centers[1:]) for (a,b,c,d), centers in RULES if (a*d-b*c) % 7}
LINES = {sum(bit((k*x % 7, k*y % 7)) for k in (1,2,3)) for x,y in POINTS[1:]}


def ambiguity_check():
    @cache
    def obstruction(forbidden):
        if forbidden & bit((0, 0)):
            return 'zero'
        if any(forbidden & mask == mask for mask in SQUARES):
            return 'square'
        if any(forbidden & mask == mask for mask in LINES):
            return 'line'
        return 'unexcluded'

    totals = Counter()
    fixed = Counter()
    edges = {source: set() for source in range(16)}
    for _, centers in RULES:
        pair = [[bit(subtract(v, u)) | bit(subtract(negate(v), u)) for v in D] for u in centers]
        for target in range(16):
            excluded = [h for h in range(1,5) if not target & (1 << (h-1))]
            rows = []
            for k in range(5):
                forbidden = pair[k][0] if k else 0
                for h in excluded:
                    forbidden |= pair[k][h]
                rows.append(forbidden)
            by_source = [rows[0]] * 16
            for source in range(16):
                if source:
                    bit_index = (source & -source).bit_length()
                    by_source[source] = by_source[source & (source-1)] | rows[bit_index]
                outcome = obstruction(by_source[source])
                totals[outcome] += 1
                if source == target:
                    fixed[outcome] += 1
                if outcome == 'unexcluded':
                    edges[source].add(target)
    assert edges[0] == set(range(1,16))
    assert all(edges[k] == {15} for k in range(1,15)) and not edges[15]
    return {'rules': len(RULES), 'mask_pairs_per_rule': 256,
            'all_transitions': dict(totals), 'equal_mask_transitions': dict(fixed),
            'unexcluded_targets': {s: sorted(t) for s,t in edges.items()}}


def reachable(start, edges):
    seen = start
    while True:
        extended = seen
        for i, row in enumerate(edges):
            if seen & (1 << i):
                extended |= row
        if extended == seen:
            return seen
        seen = extended


def fixed_collision_check():
    classes = []
    codes = set(maximum_square_codes())
    while codes:
        base = min(codes, key=sorted)
        classes.append(base)
        codes -= orbit(base)
    assert len(classes) == 3
    sizes = Counter()
    minimum = Counter()
    equality = None
    for base in classes:
        for extra in POINTS:
            if extra in base:
                continue
            alphabet = base | {extra}
            differences = Counter(subtract(a,b) for a,b in product(alphabet,repeat=2))
            rows = {point: tuple(differences[subtract(v,point)] +
                           (differences[subtract(negate(v),point)] if i else 0)
                           for i,v in enumerate(D)) for point in POINTS}
            for matrix, centers in RULES:
                cells = [rows[u] for u in centers]
                forward = [sum(1 << j for j, value in enumerate(row) if value) for row in cells]
                backward = [sum(1 << i for i, row in enumerate(cells) if row[j]) for j in range(5)]
                core = reachable(1, forward) & reachable(1, backward)
                keep = [i for i in range(5) if core & (1 << i)]
                reduced = [[cells[i][j] for j in keep] for i in keep]
                sums = list(map(sum,reduced))
                minimum[min(sums)] += 1
                sizes[len(keep)] += 1
                if equality is None and min(sums) == max(sums) == 13:
                    equality = {'alphabet': sorted(alphabet), 'matrix': matrix,
                                'states': [D[j] for j in keep], 'return_matrix': reduced}
    assert min(minimum) == 13 and equality is not None
    assert sum(minimum.values()) == 280917 and min(sizes) == 2
    return {'matrix_count': sum(minimum.values()), 'square_classes': len(classes),
            'return_orbit_count': dict(sorted(sizes.items())),
            'minimum_restricted_row_sum': dict(sorted(minimum.items())), 'equality': equality}


if __name__ == '__main__':
    print(json.dumps({'arbitrary_alphabets': ambiguity_check(),
                      'fixed_maximum_plus_one': fixed_collision_check()}, indent=2))
