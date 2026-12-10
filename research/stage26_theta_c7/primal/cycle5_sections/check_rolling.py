"""Sharp rolling maximum-bag ceiling, using the archived 1,016 cube orbits."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parents[4]
SOURCE = ROOT / 'search/upper/c7_cube_33_orbits.txt'
POINTS = tuple(product(range(7), repeat=3))
DIRECTIONS = [v for v in POINTS if v < tuple(-i % 7 for i in v)]
EXPECTED = [50135, 25727, 23237, 18494, 13961, 10228, 8052, 7046, 5285, 4069,
            3306, 2263, 1235, 575, 123]
ORBIT_MAX = [4, 19, 132, 228, 291, 253, 89]


def shifted(point, step, count=1):
    return tuple((x + count * delta) % 7 for x, delta in zip(point, step))


def rotate(mask):
    return ((mask << 1) & 127) | (mask >> 6)


def domino_starts(mask):
    return max((starts for starts in range(128)
                if not starts & rotate(starts) and not (starts | rotate(starts)) & ~mask),
               key=int.bit_count)


STARTS = [domino_starts(mask) for mask in range(128)]
MATCH = [starts.bit_count() for starts in STARTS]


def quotient_lines(step):
    coordinates = {}
    lines = []
    for point in POINTS:
        if point in coordinates:
            continue
        line = [shifted(point, step, i) for i in range(7)]
        coordinates.update({word: (len(lines), 1 << i) for i, word in enumerate(line)})
        lines.append(line)
    assert len(lines) == 49
    return [coordinates[p] for p in POINTS], lines


def cube_orbits():
    for row in SOURCE.read_text().splitlines():
        if not row or row.startswith('#'):
            continue
        orbit, stab, orbit_size, *masks = row.split()
        assert int(stab) * int(orbit_size) == 16464 and len(masks) == 7
        positions = [49 * i + j for i, value in enumerate(masks) for j in range(49)
                     if int(value, 16) & (1 << j)]
        assert len(positions) == 33
        yield int(orbit), positions


def confusable(x, y):
    return all((a - b) % 7 in (0, 1, 6) for a, b in zip(x, y))


def main():
    hist, best_by_orbit = Counter(), Counter()
    orbits = list(cube_orbits())
    assert [i for i, _ in orbits] == list(range(1016)) and len(DIRECTIONS) == 171
    assert all(not confusable(POINTS[x], POINTS[y])
               for _, positions in orbits for x, y in combinations(positions, 2))
    best = [0] * len(orbits)
    sharp_witness = None
    for step in DIRECTIONS:
        coordinates, lines = quotient_lines(step)
        for orbit, positions in orbits:
            masks = [0] * 49
            for p in positions:
                q, bit = coordinates[p]
                masks[q] |= bit
            number = sum(MATCH[mask] for mask in masks)
            hist[number] += 1
            best[orbit] = max(best[orbit], number)
            if orbit == 215 and step == (1, 2, 6):
                starts = [line[i] for line, mask in zip(lines, masks)
                          for i in range(7) if STARTS[mask] & (1 << i)]
                cube = {POINTS[p] for p in positions}
                assert len(starts) == number == 14
                assert {shifted(w, step, j) for w in starts for j in (0, 1)} <= cube
                sharp_witness = [(i,) + shifted(w, step, i) for i in range(7) for w in starts]
    assert hist == Counter(dict(enumerate(EXPECTED)))
    best_by_orbit.update(best)
    assert best_by_orbit == Counter(dict(enumerate(ORBIT_MAX, 8)))
    assert sharp_witness is not None and len(sharp_witness) == 98
    assert all(not confusable(x, y) for x, y in combinations(sharp_witness, 2))
    print("Matching histogram:", sorted(hist.items()))
    print("Best matching by orbit:", sorted(best_by_orbit.items()))
    print("Sharp physical witness: orbit 215, slope (1,2,6), first slice", sharp_witness[:14])


if __name__ == "__main__":
    main()
