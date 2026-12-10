"""Exact zero-offset three-step packing for the Fibonacci circle recurrence."""

from itertools import product
import json


def close(x, y):
    return all((a - b) % 7 in (0, 1, 6) for a, b in zip(x, y))


def row_at(i):
    return [(i, j, (i + j + e) % 7) for j, e in product(range(7), range(2))]


def solve():
    first, second = row_at(0), row_at(1)
    conflicts = [sum(1 << j for j, v in enumerate(first) if i != j and close(u, v))
                 for i, u in enumerate(first)]
    rows = [mask for mask in range(1 << 14) if all(
        not (mask & (1 << j) and mask & bad) for j, bad in enumerate(conflicts))]
    cross = [sum(1 << j for j, v in enumerate(second) if close(u, v)) for u in first]
    compatible = {}
    for row in rows:
        forbidden = 0
        for j, bad in enumerate(cross):
            if row & (1 << j):
                forbidden |= bad
        compatible[row] = [nxt for nxt in rows if not (nxt & forbidden)]

    def translate(mask):
        return ((mask << 2) % (1 << 14)) | (mask >> 12)

    origins = set(rows)
    best_size, best_words, classes = 0, None, 0
    while origins:
        start = min(origins)
        copy = start
        for _ in range(7):
            origins.discard(copy)
            copy = translate(copy)
        classes += 1
        layer = {start: start.bit_count()}
        previous = []
        for i in range(1, 7):
            nxt, parent = {}, {}
            for row, value in layer.items():
                for candidate in compatible[row]:
                    size = value + candidate.bit_count()
                    if size > nxt.get(candidate, -1):
                        nxt[candidate] = size
                        parent[candidate] = row
            layer = nxt
            previous.append(parent)
        for last, value in layer.items():
            if start not in compatible[last] or value <= best_size:
                continue
            path = [last]
            for parent in reversed(previous):
                path.append(parent[path[-1]])
            best_size = value
            best_words = [word for i, mask in enumerate(reversed(path))
                          for j, word in enumerate(row_at(i)) if mask & (1 << j)]
    assert len(best_words) == best_size == 16
    assert all(not close(u,v) for j,u in enumerate(best_words) for v in best_words[:j])
    return {'admissible_rows': len(rows), 'first_row_orbits': classes,
            'physical_words_available': 98, 'independence': best_size, 'witness': best_words}


if __name__ == '__main__':
    print(json.dumps(solve(), indent=2))
