"""Exact contact constraints and continuous components of the maximum heptagon square packings."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json
import sys

DUAL = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(DUAL))
from verify_record_square_skew import maximum_square_codes


def contact_graphs(words):
    """An arc i -> j forces j to join any positive slide of i along this axis."""
    width = len(words[0])
    graphs = [[1 << i for i in range(len(words))] for _ in range(width)]
    for i, j in combinations(range(len(words)), 2):
        delta = [(b-a) % 7 for a, b in zip(words[i], words[j], strict=True)]
        separating = [k for k, value in enumerate(delta) if 2 <= value <= 5]
        assert separating
        if len(separating) == 1:
            k = separating[0]
            if delta[k] == 2:
                graphs[k][i] |= 1 << j
            if delta[k] == 5:
                graphs[k][j] |= 1 << i
    return graphs


def reachability(graph):
    reach = list(graph)
    for pivot, successors in enumerate(reach):
        bit = 1 << pivot
        for i, accessible in enumerate(reach):
            if accessible & bit:
                reach[i] |= successors
    return reach


def components(reach):
    unseen = set(range(len(reach)))
    sizes = []
    while unseen:
        i = min(unseen)
        group = {j for j in unseen if reach[i] & (1 << j) and reach[j] & (1 << i)}
        unseen -= group
        sizes.append(len(group))
    return sorted(sizes, reverse=True)


def closed_sets(reach):
    # All closed subsets are unions of the principal successor sets.
    unions = {0}
    for principal in reach:
        unions.update([other | principal for other in unions])
    return sorted(unions - {0})


def slide(words, axis, moved):
    return frozenset(tuple((value + int(k == axis and bool(moved & (1 << i)))) % 7
                           for k, value in enumerate(word)) for i, word in enumerate(words))


def rooted_orientation(code, root):
    """Signed difference of the two oriented, unoriented-in-time knight-step counts."""
    x, y = root
    return sum(int(((x+j) % 7, (y+2*j) % 7) in code)
               - int(((x+j) % 7, (y-2*j) % 7) in code) for j in (-1, 1))


def square_components():
    codes = set(maximum_square_codes())
    neighbors = {code: set() for code in codes}
    for code in codes:
        words = sorted(code)
        for axis, graph in enumerate(contact_graphs(words)):
            for moved in closed_sets(reachability(graph)):
                following = slide(words, axis, moved)
                assert following in codes
                neighbors[code].add(following)
                neighbors[following].add(code)
    unseen = set(codes)
    parts = []
    while unseen:
        start = unseen.pop()
        component, frontier = {start}, [start]
        while frontier:
            adjacent = neighbors[frontier.pop()] & unseen
            unseen -= adjacent
            component.update(adjacent)
            frontier.extend(adjacent)
        parts.append(component)
    reflected = [{frozenset(((-x) % 7, y) for x, y in code) for code in part} for part in parts]
    assert all(part in parts for part in reflected)
    assert len(parts) == 2
    signs = []
    for part in parts:
        totals = {sum(rooted_orientation(code, p) for p in code) for code in part}
        assert totals in ({10,12}, {-10,-12})
        sign = 1 if 10 in totals else -1
        signs.append(sign)
        assert all(sign*rooted_orientation(code, p) >= 0 for code in part for p in code)
        assert all(sum(rooted_orientation(code, p) != 0 for p in code) >= 7 for code in part)
    assert set(signs) == {-1,1}
    overlap = max(len(left & right) for left in parts[0] for right in parts[1])
    # One vacancy and three continuous single-center slides change handedness.
    first = frozenset([(0,0), (0,2), (1,4), (2,0), (2,2), (3,4), (4,1), (4,6), (5,3)])
    vacancy_path = [first]
    for old, new in [((4,6),(5,6)), ((3,4),(3,5)), ((5,3),(4,3))]:
        assert sum(min((x-y) % 7, (y-x) % 7) for x, y in zip(old, new)) == 1
        assert old in vacancy_path[-1] and new not in vacancy_path[-1]
        vacancy_path.append((vacancy_path[-1] - {old}) | {new})
    for code in vacancy_path:
        contact_graphs(sorted(code))
    start_classes = [i for i, part in enumerate(parts) if any(first < code for code in part)]
    end_classes = [i for i, part in enumerate(parts) if any(vacancy_path[-1] < code for code in part)]
    assert len(start_classes) == len(end_classes) == 1 and start_classes != end_classes
    start_code = min((sorted(code) for code in parts[start_classes[0]] if first < code))
    end_code = min((sorted(code) for code in parts[end_classes[0]] if vacancy_path[-1] < code))
    return {'integer_packings': len(codes), 'component_sizes': sorted((len(part) for part in parts), reverse=True),
            'components_fixed_by_first_axis_reflection': sum(part == image for part, image in zip(parts, reflected)),
            'unit_move_degrees': sorted(set(map(len, neighbors.values()))),
            'undirected_unit_moves': sum(map(len, neighbors.values())) // 2,
            'absolute_global_rooted_orientation': [10,12],
            'minimum_number_of_orientation_informative_roots':
                min(sum(rooted_orientation(code, p) != 0 for p in code) for code in codes),
            'maximum_cross_component_overlap': overlap,
            'one_vacancy_path': [start_code, *(sorted(code) for code in vacancy_path), end_code]}


def main():
    root = DUAL.parents[3]
    cube = root / 'external/c7_proof_bundle/certificates/witness_k3_33.json'
    seeds = root / 'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds'
    tests = {'square': [((7*k//10) % 7, (21*k//10) % 7) for k in range(10)],
             'cube': json.loads(cube.read_text())['words']}
    for n, size in [(4, 108), (5, 367)]:
        tests[f'd{n}_size{size}'] = [tuple(map(int, row.split()))
                                     for row in (seeds / f'seed_d{n}_{size}.txt').read_text().splitlines() if row.strip()]
    profiles = {}
    for name, words in tests.items():
        axes = []
        for graph in contact_graphs(words):
            reach = reachability(graph)
            sizes = components(reach)
            axes.append({'component_sizes': dict(sorted(Counter(sizes).items())),
                         'minimum_positive_slide': min(mask.bit_count() for mask in reach)})
        profiles[name] = axes
    print(json.dumps({'square_space': square_components(), 'contacts': profiles}, indent=2))


if __name__ == '__main__':
    main()
