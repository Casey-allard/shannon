"""Exhaustive regular-cyclic transport tests on maximum heptagon-square codes."""

from collections import Counter
from itertools import islice, permutations, product
import json
import math

import numpy as np

from verify_record_square_skew import maximum_square_codes, orbit


def transport_test(code, modulus):
    words = sorted(code)
    n, size = len(words[0]), len(words)
    translations = list(product(range(modulus), repeat=n))
    assert len(translations) <= 64
    masks = np.zeros((size, size), dtype=np.uint64)
    for i, source in enumerate(words):
        for j, target in enumerate(words):
            masks[i, j] = sum(1 << t for t, offset in enumerate(translations)
                              if all((v-u-d) % modulus in (0, 1, modulus-1)
                                     for u, v, d in zip(source, target, offset)))
    # Every circular ordering has a unique representative beginning at word 0.
    candidates = permutations(range(1, size))
    histogram = Counter()
    best, best_order = -1, None
    while batch := list(islice(candidates, 2048)):
        order = np.array([(0, *p) for p in batch], dtype=np.int16)
        covered = np.zeros(len(order), dtype=np.uint64)
        for step in range(size):
            images = np.roll(order, -step, axis=1)
            covered |= np.bitwise_and.reduce(masks[order, images], axis=1)
        counts = [int(mask).bit_count() for mask in covered]
        histogram.update(counts)
        if max(counts) > best:
            best = max(counts)
            best_order = [words[i] for i in order[counts.index(best)]]
    assert sum(histogram.values()) == math.factorial(size-1)
    return {'size': size, 'total_translations': len(translations),
            'max_covered_by_regular_cycle': best, 'complete_circular_orders': histogram[len(translations)],
            'circular_orders_examined': sum(histogram.values()), 'best_order': best_order}


def rounded_square_test(classes):
    """Check all circle characters and offsets for a cyclic ten-word labeling."""
    counts = Counter()
    best = {}
    examples = {}
    for a, b in product(range(10), repeat=2):
        if math.gcd(math.gcd(a, b), 10) != 1:
            continue
        holes = []
        for location in product(range(7), repeat=2):
            covered = any(all(min((7*s*k-10*t) % 70, (10*t-7*s*k) % 70) <= 10
                              for s, t in zip((a, b), location)) for k in range(10))
            if not covered:
                holes.append(location)
        for c, d in product(range(10), repeat=2):
            code = frozenset((((7*a*k+c)//10) % 7, ((7*b*k+d)//10) % 7) for k in range(10))
            if code in classes:
                label = classes[code]
                counts[label] += 1
                if 49-len(holes) > best.get(label, -1):
                    best[label] = 49-len(holes)
                    examples[label] = {'slopes': [a, b], 'offset_numerators': [c, d], 'holes': holes}
    assert set(best.values()) == {45} and set(examples) == set(classes.values())
    return [{'class': label, 'matching_parameters': counts[label], 'coverage': best[label],
             **examples[label]} for label in sorted(best)]


def main():
    square_codes = set(maximum_square_codes())
    assert len(square_codes) == 980
    results = []
    classes = {}
    while square_codes:
        code = min(square_codes, key=lambda s: sorted(s))
        copies = orbit(code)
        assert copies <= square_codes
        square_codes.difference_update(copies)
        classes.update({c: len(results) for c in copies})
        results.append({'graph': 'C7^2', 'orbit_size': len(copies), **transport_test(code, 7)})
    assert sorted(r['orbit_size'] for r in results) == [196, 392, 392]
    assert all(r['max_covered_by_regular_cycle'] == 45 and r['complete_circular_orders'] == 0 for r in results)
    for q, code in [(5, {(i, 2*i % 5) for i in range(5)}), (7, {(0,), (2,), (4,)})]:
        result = transport_test(code, q)
        assert result['max_covered_by_regular_cycle'] == result['total_translations']
        results.append({'graph': f'C{q}^{len(next(iter(code)))}', **result})
    print(json.dumps({'circular_orders': results, 'rounded_square': rounded_square_test(classes)}, indent=2))


if __name__ == '__main__':
    main()
