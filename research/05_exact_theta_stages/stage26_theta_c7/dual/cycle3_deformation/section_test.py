"""Measure orientation changes between adjacent saturated square sections of physical codes."""
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
from check_slides import rooted_orientation

ROOT = Path(__file__).resolve().parents[5]


def section_counts(words, axes):
    tail = [i for i in range(len(words[0])) if i not in axes]
    sections = {s: set() for s in product(range(7), repeat=len(tail))}
    for word in words:
        prefix = tuple(word[i] for i in axes)
        for s in product(*[((word[i]-1) % 7, word[i]) for i in tail]):
            assert prefix not in sections[s]
            sections[s].add(prefix)
    full = {s: bag for s, bag in sections.items() if len(bag) == 10}
    scores = {s: sum(rooted_orientation(bag,p) for p in bag) for s, bag in full.items()}
    assert all(abs(value) in (10,12) for value in scores.values())
    count = Counter(sections=len(sections), saturated=len(full))
    if min(scores.values(), default=0) < 0 < max(scores.values(), default=0):
        count['axis_choices_containing_both_signs'] += 1
    for s in full:
        for k in range(len(tail)):
            t = s[:k] + ((s[k]+1) % 7,) + s[k+1:]
            if t not in full:
                continue
            if scores[s]*scores[t] < 0:
                overlap = len(full[s] & full[t])
                assert overlap <= 6
                count['opposite_adjacent'] += 1
                count[f'opposite_overlap_{overlap}'] += 1
            else:
                count['same_adjacent'] += 1
    return count


def analyze(words):
    total = Counter()
    for axes in combinations(range(len(words[0])), 2):
        total.update(section_counts(words,axes))
    return total


def main():
    reps = sorted(row for row in (ROOT/'search/upper/c7_cube_33_orbits.txt').read_text().splitlines()
                  if row and not row.startswith('#'))
    assert len(reps) == 1016
    orbit_totals, orbit_flips, mixed_axes = Counter(), Counter(), Counter()
    for row in reps:
        _, _, _, *masks = row.split()
        words = [(i,j,k) for i, bits in enumerate(masks) for j,k in product(range(7),repeat=2)
                 if int(bits,16) & (1 << (7*j+k))]
        assert len(words) == 33
        values = analyze(words)
        orbit_totals.update(values)
        orbit_flips[values['opposite_adjacent']] += 1
        mixed_axes[values['axis_choices_containing_both_signs']] += 1
    output = {'cube_orbits_unweighted': dict(sorted(orbit_totals.items())),
              'cube_orbits_by_opposite_count': dict(sorted(orbit_flips.items())),
              'cube_orbits_by_count_of_axes_with_both_signs': dict(sorted(mixed_axes.items()))}
    seeds = ROOT/'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds'
    for n, size in [(4,108), (5,367)]:
        words = [tuple(map(int,row.split())) for row in (seeds/f'seed_d{n}_{size}.txt').read_text().splitlines() if row.strip()]
        output[f'd{n}_size{size}'] = dict(sorted(analyze(words).items()))
    print(json.dumps(output, indent=2))


if __name__ == '__main__':
    main()
