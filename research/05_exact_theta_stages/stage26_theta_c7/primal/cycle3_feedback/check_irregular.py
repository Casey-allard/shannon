"""Physical and exact Perron checks for two five-state stationary encoders."""

import argparse
import itertools
import json
from collections import Counter
from pathlib import Path


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[3] / "02_discovery_stages/stage18/strikes/r4b_k2_VT_C5.json"
SPACE = list(itertools.product(range(5), range(49), range(5)))
INDEX = {arc: index for index, arc in enumerate(SPACE)}
SCALE = 10**12


def close(a, b, modulus):
    return (a - b) % modulus in (0, 1, modulus - 1)


def conflict(first, second):
    i, word, j = first
    k, other, last = second
    if i == k and word == other:
        return True
    return ((i - k) % 5 in (0, 2, 3)
            and close(word // 7, other // 7, 7)
            and close(word % 7, other % 7, 7)
            and close(j, last, 5))


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def maximal(candidates, excluded, chosen, neighbors):
    """Bron–Kerbosch on the compatibility graph; yield maximal completions."""
    if not candidates:
        if not excluded:
            yield chosen
        return
    pivot = max(indices(candidates | excluded),
                key=lambda i: (candidates & neighbors[i]).bit_count())
    for i in indices(candidates & ~neighbors[pivot]):
        bit = 1 << i
        yield from maximal(candidates & neighbors[i], excluded & neighbors[i],
                           chosen | bit, neighbors)
        candidates ^= bit
        excluded |= bit


def matrix(rows):
    result = [0] * 25
    for i, _, j in rows:
        result[5 * i + j] += 1
    return tuple(result)


def leading_minors(m, numerator):
    """Exact leading principal determinants of numerator I - SCALE M."""
    a = [[(numerator if i == j else 0) - SCALE * m[5 * i + j]
          for j in range(5)] for i in range(5)]
    previous = 1
    minors = []
    for k in range(5):
        pivot = a[k][k]
        minors.append(pivot)
        if k == 4 or pivot == 0:
            break
        for i in range(k + 1, 5):
            for j in range(k + 1, 5):
                a[i][j] = (a[i][j] * pivot - a[i][k] * a[k][j]) // previous
        previous = pivot
    return minors


def upper(m, numerator):
    minors = leading_minors(m, numerator)
    # Positive pivots in the Z-matrix elimination give a nonnegative inverse.
    return len(minors) == 5 and min(minors) > 0


def audit_witness(rows, lower):
    assert len(set(rows)) == len(rows)
    assert all(not conflict(a, b) for a, b in itertools.combinations(rows, 2))
    m = matrix(rows)
    lower_minors = leading_minors(m, lower)
    assert len(lower_minors) == 5 and lower_minors[-1] < 0
    assert upper(m, lower + 1)
    return m


def saturations(rows):
    histogram = Counter()
    phases = Counter()
    for x, y in itertools.product(range(7), repeat=2):
        cells = [(i, j) for i, w, j in rows
                 if (w // 7 - x) % 7 < 2 and (w % 7 - y) % 7 < 2]
        histogram[len(cells)] += 1
        if len(cells) == 5:
            phase, = [(s, t) for s in (-1, 1) for t in range(5)
                      if all(j == (s * i + t) % 5 for i, j in cells)]
            phases[phase] += 1
    return dict(sorted(histogram.items())), dict(sorted(phases.items()))


def repair_matrices(rows, number):
    seed = [INDEX[arc] for arc in rows]
    by_blockers = {}
    for v, arc in enumerate(SPACE):
        blockers = tuple(i for i in seed if conflict(arc, SPACE[i]))
        if len(blockers) <= number:
            by_blockers[blockers] = by_blockers.get(blockers, 0) | (1 << v)
    eligible = list(indices(sum(by_blockers.values())))
    neighbors = {i: sum(1 << j for j in eligible if not conflict(SPACE[i], SPACE[j]))
                 for i in eligible}
    base = matrix(rows)
    for deletion in itertools.combinations(seed, number):
        pocket = 0
        retained = list(base)
        for i in deletion:
            src, _, dst = SPACE[i]
            retained[5 * src + dst] -= 1
        for width in range(number + 1):
            for part in itertools.combinations(deletion, width):
                pocket |= by_blockers.get(part, 0)
        for extra in maximal(pocket, 0, 0, neighbors):
            result = list(retained)
            for i in indices(extra):
                src, _, dst = SPACE[i]
                result[5 * src + dst] += 1
            yield tuple(result)


def strip_matrices(rows):
    for axis, start, width, sign, offset in itertools.product(
            (0, 1), range(7), (1, 2, 3), (-1, 1), range(5)):
        if (sign, offset) == (1, 0):
            continue
        transformed = []
        for i, word, j in rows:
            x = (word // 7, word % 7)[axis]
            if (x - start) % 7 < width:
                j = (sign * j + offset) % 5
            transformed.append((i, word, j))
        blocked = [0] * len(rows)
        for a, b in itertools.combinations(range(len(rows)), 2):
            if conflict(transformed[a], transformed[b]):
                blocked[a] |= 1 << b
                blocked[b] |= 1 << a
        active = sum(1 << i for i, b in enumerate(blocked) if b)
        fixed = ((1 << len(rows)) - 1) ^ active
        compatible = [active & ~(b | 1 << i) for i, b in enumerate(blocked)]
        for patch in maximal(active, 0, 0, compatible):
            yield matrix(transformed[i] for i in indices(fixed | patch))


def check_menu(name, matrices, bound):
    seen = set()
    count = 0
    for m in matrices:
        count += 1
        if m not in seen:
            assert upper(m, bound), (name, m)
            seen.add(m)
    print(name, count, "maximal completions,", len(seen), "matrices")


def main():
    options = argparse.ArgumentParser()
    options.add_argument("--full", action="store_true")
    args = options.parse_args()
    original = json.loads(ARCHIVE.read_text())
    large = list(map(tuple, original["max_card_edges"]))
    repaired = list(map(tuple, json.loads((HERE / "deterministic47.json").read_text())))
    low_large = 10205569430400
    low_repaired = 10273686147724
    for name, rows, lower in (("archival 51", large, low_large),
                              ("repaired 47", repaired, low_repaired)):
        m = audit_witness(rows, lower)
        print(name, "rho strictly between", lower, "and", lower + 1,
              "over", SCALE, "; row sums", [sum(m[i:i + 5]) for i in range(0, 25, 5)])
        print("square counts and saturated phases", *saturations(rows))
    if args.full:
        check_menu("51 delete four", repair_matrices(large, 4), low_large + 1)
        choices = {}
        for edge in map(tuple, original["best_rho_edges"]):
            choices.setdefault(edge[:2], []).append(edge)
        for index, seed in enumerate(itertools.product(*choices.values())):
            check_menu(f"47 resolution {index} delete two",
                       repair_matrices(seed, 2), low_repaired + 1)
        check_menu("repaired 47 delete three", repair_matrices(repaired, 3), low_repaired + 1)
        check_menu("51 destination twists", strip_matrices(large), low_large + 1)
        check_menu("repaired 47 destination twists", strip_matrices(repaired), low_repaired + 1)


if __name__ == "__main__":
    main()
