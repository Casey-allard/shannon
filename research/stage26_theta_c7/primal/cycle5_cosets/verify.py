"""Independently verify 13,860 physical two-cube covers, using only the standard library."""
from collections import Counter
from itertools import combinations, product
from functools import lru_cache
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
COORDINATES = list(product(range(7),repeat=4))


def encode(a,b,c,d):
    return 343*(a%7)+49*(b%7)+7*(c%7)+d%7


def translate(label, offset):
    a,b,c,d = COORDINATES[label]
    w,x,y,z = COORDINATES[offset]
    return encode(a+w,b+x,c+y,d+z)


def image(checks, alphabet):
    # Build the image by successively adjoining a multiple of each column.
    labels = {0}
    for col in zip(*checks):
        terms = [encode(*(v*scale for v in col)) for scale in alphabet]
        labels = {translate(label,term) for label in labels for term in terms}
    return labels


def main():
    charts = json.loads((HERE.parent/'cycle4_cosets/classes.json').read_text())
    seeds = json.loads((HERE/'seeds.json').read_text())
    groups = [json.loads(line) for line in (HERE/'covers.jsonl').read_text().splitlines()]
    expected = json.loads((HERE/'results.json').read_text())
    assert len(seeds)==154 and len(groups)==308
    grouped = {(chart,removed):covers for chart,removed,covers in groups}
    assert len(grouped)==308
    counts = Counter()
    joint = Counter()
    ambient = (1 << 2401)-1
    for name, near in seeds.items():
        chart = int(name)
        assert len(near)==len(set(near))==11
        forbidden = image(charts[chart]['rows'], (-1,0,1))
        corner = image(charts[chart]['rows'], (0,1))
        assert len(corner)==128
        blocked = {s:sum(1 << translate(s,delta) for delta in forbidden) for s in near}
        clashes = [(s,t) for s,t in combinations(near,2) if blocked[s] & (1 << t)]
        assert len(clashes)==1

        @lru_cache(maxsize=None)
        def cube(center):
            return sum(1 << translate(center,delta) for delta in corner)

        for removed in clashes[0]:
            covers = grouped.pop((chart,removed))
            code = [s for s in near if s!=removed]
            assert len(covers)==45
            for (s,t),(a,b) in zip(combinations(code,2),covers,strict=True):
                available = ambient
                for keep in code:
                    if keep!=s and keep!=t:
                        available &= ~blocked[keep]
                assert available & (1 << s) and available & (1 << t)
                assert cube(a) & (1 << s) and cube(b) & (1 << t)
                assert available & ~(cube(a) | cube(b)) == 0, (chart,removed,s,t)
                counts[available.bit_count()] += 1
                joint[(available & blocked[s] & blocked[t]).bit_count()] += 1
    assert not grouped
    assert dict(sorted(counts.items())) == {int(k):v for k,v in expected['pool_size_histogram'].items()}
    assert dict(sorted(joint.items())) == {int(k):v for k,v in expected['joint_candidate_histogram'].items()}
    assert sum(counts.values())==13860
    print(f'Verified {sum(counts.values()):,} distinct labeled release cases and their two physical covers.')
    print(f'Largest pool: {max(counts)} syndromes. Joint-candidate cases: {sum(joint.values())-joint[0]:,}.')


if __name__=='__main__':
    main()
