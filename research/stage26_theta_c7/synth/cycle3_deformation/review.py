"""Independent square-component replay with direct integer endpoint moves."""

from collections import Counter
from functools import cache
from itertools import permutations, product
import json


def rotate(mask):
    return ((mask << 1) & 127) | (mask >> 6)


def transpose(packing):
    return tuple(sum(1 << x for x, row in enumerate(packing) if row & (1 << y))
                 for y in range(7))


def square_maxima():
    rows = [mask for mask in range(128) if not mask & rotate(mask)]
    compatible = {}
    for row in rows:
        left = (row >> 1) | ((row & 1) << 6)
        forbidden = left | row | rotate(row)
        compatible[row] = [nxt for nxt in rows if not (nxt & forbidden)]

    @cache
    def fill(last, first, remaining, needed):
        if not remaining:
            return [()] if needed == 0 and first in compatible[last] else []
        if not 0 <= needed <= 3*remaining:
            return []
        return [(nxt,) + suffix for nxt in compatible[last]
                for suffix in fill(nxt, first, remaining-1, needed-nxt.bit_count())]

    packings = {(start,) + suffix for start in rows
                for suffix in fill(start, start, 6, 10-start.bit_count())}
    assert len(packings) == 980
    return rows, packings


def words(packing):
    return {(x, y) for x, row in enumerate(packing) for y in range(7) if row & (1 << y)}


def vacancy_witness(sources, targets):
    def adjacent(p,q):
        return sum(min((x-y) % 7, (y-x) % 7) for x,y in zip(p,q)) == 1

    def safe(p,rest):
        return all(any((x-y) % 7 in (2,3,4,5) for x,y in zip(p,q)) for q in rest)

    for a in sorted(sources, key=sorted):
        for b in sorted(targets, key=sorted):
            if len(a & b) != 6:
                continue
            for removed_a in sorted(a-b):
                starts = (a-b) - {removed_a}
                for missing_b in sorted(b-a):
                    ends = (b-a) - {missing_b}
                    for order in permutations(sorted(starts)):
                        for targets_in_order in permutations(sorted(ends)):
                            if not all(adjacent(p,q) for p,q in zip(order,targets_in_order)):
                                continue
                            current = a - {removed_a}
                            for p,q in zip(order,targets_in_order):
                                current.remove(p)
                                if not safe(q,current):
                                    break
                                current.add(q)
                            else:
                                assert current == b - {missing_b}
                                return {'start': sorted(a), 'remove': removed_a,
                                        'unit_moves':list(zip(order,targets_in_order)),
                                        'insert': missing_b, 'finish': sorted(b)}
    raise AssertionError('no three-slide witness')


def orientation(parts):
    sets = [[words(p) for p in part] for part in parts]
    histograms = []
    signs = []
    for part in sets:
        hist = Counter()
        for points in part:
            scores = []
            for x,y in points:
                positive = sum(((x+d) % 7, (y+2*d) % 7) in points for d in (-1,1))
                negative = sum(((x+d) % 7, (y-2*d) % 7) in points for d in (-1,1))
                scores.append(positive - negative)
            assert min(scores) >= 0 or max(scores) <= 0
            hist[tuple(sorted(scores))] += 1
        signs.append({1 if sum(k)>0 else -1 for k in hist})
        histograms.append([{'individual_scores':list(k), 'packings':v} for k,v in sorted(hist.items())])
    assert signs in [[{1},{-1}],[{-1},{1}]]
    assert min(sum(x != 0 for x in k['individual_scores']) for h in histograms for k in h) == 7
    assert {abs(sum(k['individual_scores'])) for h in histograms for k in h} == {10,12}
    overlap = Counter(len(a & b) for a in sets[0] for b in sets[1])
    assert max(overlap)==6
    return {'score_histograms': sorted(histograms, key=lambda h:h[0]['individual_scores']),
            'overlap_across_components': dict(sorted(overlap.items())),
            'one_vacancy_three_slides': vacancy_witness(sets[signs.index({-1})],sets[signs.index({1})])}


def energy_components(parts):
    def physical_mask(packing):
        return sum(row << (7*x) for x, row in enumerate(packing))

    bit_parts = [{physical_mask(p) for p in part} for part in parts]
    origins = set.union(*bit_parts)
    swaps = {p:set() for p in origins}
    extensions = {}
    for p in origins:
        for j in range(49):
            if p >> j & 1:
                extensions.setdefault(p ^ (1 << j), []).append(p)
    for bucket in extensions.values():
        for p in bucket:
            swaps[p].update(q for q in bucket if p != q)
    edges = sum(map(len,swaps.values()))//2
    assert edges == 2156
    for part in bit_parts:
        todo = [next(iter(part))]
        found = set(todo)
        while todo:
            extra = swaps[todo.pop()] - found
            todo.extend(extra)
            found.update(extra)
        assert found == part
    neighborhoods = [sum(1 << (7*((i//7+dx)%7) + (i%7+dy)%7)
                         for dx,dy in product(range(-1,2),repeat=2)) for i in range(49)]
    collision_histogram = Counter()
    for p in bit_parts[0]:
        occupied_neighborhoods = [mask for j,mask in enumerate(neighborhoods) if p >> j & 1]
        for q in bit_parts[1]:
            collision_histogram[sum((mask&q).bit_count() for mask in occupied_neighborhoods)] += 1
    assert min(collision_histogram) == 14
    return {'single_word_swap_edges': edges, 'swap_components_agree_with_slide_components': True,
            'cross_collision_histogram': dict(sorted(collision_histogram.items()))}


def verify():
    rows, packings = square_maxima()
    options = {row: {(row ^ moved) | rotate(moved) for moved in range(128)
                     if not (moved & ~row)} for row in rows}
    neighbors = {packing: set() for packing in packings}
    for start in packings:
        for finish in product(*(options[row] for row in start)):
            if finish == start or finish not in packings:
                continue
            for a,b in ((start,finish), (transpose(start),transpose(finish))):
                neighbors[a].add(b)
                neighbors[b].add(a)
    components = []
    unseen = set(packings)
    while unseen:
        todo = [unseen.pop()]
        found = set(todo)
        while todo:
            extra = neighbors[todo.pop()] & unseen
            found.update(extra)
            unseen -= extra
            todo.extend(extra)
        components.append(found)
    assert sorted(map(len,components)) == [490,490]
    reflection = {tuple(p[-j] for j in range(7)) for p in components[0]}
    assert reflection == components[1]
    assert Counter(map(len,neighbors.values())) == {40:980}
    return {'maximum_packings': len(packings), 'degree_of_each_packing': 40,
            'undirected_edges': sum(map(len,neighbors.values()))//2,
            'component_sizes': sorted(map(len,components)), 'reflection_exchanges_components': True,
            **orientation(components), **energy_components(components)}


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
