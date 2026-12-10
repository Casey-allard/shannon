"""Audit the shared film and collision-energy interpretations on physical square packings."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify_record_square_skew import maximum_square_codes


def distance(a, b):
    return min((a-b) % 7, (b-a) % 7)


def close(a, b):
    return all(distance(x,y) <= 1 for x,y in zip(a,b,strict=True))


def surface(code):
    n = len(next(iter(code)))
    cells = set()
    for word in code:
        footprint = {tuple((x+b) % 7 for x,b in zip(word,corner))
                     for corner in product((0,1), repeat=n)}
        assert not (cells & footprint)
        cells.update(footprint)
    boundary = 0
    for cell in cells:
        for axis, step in product(range(n), (-1,1)):
            neighbor = cell[:axis] + ((cell[axis]+step) % 7,) + cell[axis+1:]
            boundary += neighbor not in cells
    shared = 0
    for u,v in combinations(code,2):
        differences = [distance(x,y) for x,y in zip(u,v)]
        if differences.count(2) == 1 and max(differences) == 2:
            shared += 2**differences.count(0)
    assert boundary == n*len(cells) - 2*shared
    films = boundary + shared
    assert 2*films == n*len(cells) + boundary
    return len(cells), boundary, films


def minimizing_components(codes):
    cores = defaultdict(list)
    for code in codes:
        for word in code:
            cores[code - {word}].append(code)
    neighbors = {code: set() for code in codes}
    for alternatives in cores.values():
        for left, right in combinations(alternatives, 2):
            neighbors[left].add(right)
            neighbors[right].add(left)
    assert sum(map(len, neighbors.values())) // 2 == 2156
    parts, unseen = [], set(codes)
    while unseen:
        start = unseen.pop()
        reached, frontier = {start}, [start]
        while frontier:
            fresh = neighbors[frontier.pop()] & unseen
            unseen -= fresh
            reached.update(fresh)
            frontier.extend(fresh)
        parts.append(reached)
    assert sorted(map(len,parts)) == [490,490]
    assert {frozenset(((-x) % 7, y) for x,y in c) for c in parts[0]} == parts[1]

    def mask(points):
        return sum(1 << (7*x+y) for x,y in points)
    halos = {(x,y): mask({((x+i) % 7, (y+j) % 7) for i,j in product((-1,0,1),repeat=2)})
             for x,y in product(range(7),repeat=2)}
    others = [mask(code) for code in parts[1]]
    costs = Counter()
    for code in parts[0]:
        contacts = [halos[p] for p in code]
        costs.update(sum((h & other).bit_count() for h in contacts) for other in others)
    assert sum(costs.values()) == 490**2 and min(costs) == 14 and costs[14] == 784


def verify_sphere_contacts():
    # In units of the center-to-center axial distance, the contact distance
    # squared is 1 for the central-to-outer pair and 2 for two outer spheres.
    outer = [tuple(sign if j == axis else 0 for j in range(3))
             for axis,sign in product(range(3),(-1,1))]
    origin = (0,0,0)
    hits = 0
    for p,q in combinations([origin]+outer,2):
        squared_distance = sum((x-y)**2 for x,y in zip(p,q))
        hit = squared_distance == (1 if p == origin else 2)
        assert hit == close(p,q)
        hits += hit
    assert hits == 18


def main():
    nine = set(product((0,2,4), repeat=2))
    assert surface(nine) == (36,24,48)
    assert Fraction(sum(close(x,y) for x,y in product(nine,repeat=2)), len(nine)**2) == Fraction(1,9)
    codes = list(maximum_square_codes())
    counts = Counter(surface(code) for code in codes)
    assert counts == {(40,28,54):784, (40,30,55):196}
    assert Fraction(24,36) < Fraction(28,40)
    ten = {((7*k//10) % 7, (21*k//10) % 7) for k in range(10)}
    assert sum(close(x,y) for x,y in product(ten,repeat=2)) == 10
    grid = tuple(product(range(7), repeat=2))
    assert sum(close(x,y) for x,y in product(grid,repeat=2)) == 49*9
    minimizing_components(codes)
    verify_sphere_contacts()
    print('9 squares cover 36 cells, with 24 exterior edges and 48 exterior or shared edges.')
    print('Among 980 ten-square optima, 784 have 28 exterior edges and 196 have 30.')
    print('Per occupied cell, the nine-square patch exposes less boundary than any ten-square optimum.')
    print('The minimizing distributions have two components. The best direct mixture across them peaks at 3/25.')


if __name__ == '__main__':
    main()
