"""Check fixed eight-coset local repairs in seven physical heptagon coordinates."""
import argparse
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / 'cycle4_cosets'
ENCODE = np.array([343,49,7,1], dtype=np.int16)
POINTS = np.array(list(product(range(7),repeat=4)), dtype=np.int16)
TRITS = np.array(list(product((-1,0,1),repeat=7)), dtype=np.int16)
CORNERS = np.array(list(product((0,1),repeat=7)), dtype=np.int16)


def generate_seeds(cases):
    source = PREVIOUS / 'search.cpp'
    rows = [' '.join(map(str, [i] + sum(c['rows'], []))) for i,c in enumerate(cases)]
    with TemporaryDirectory(dir=HERE) as temp:
        binary = Path(temp) / 'search'
        subprocess.run(['c++','-O3','-std=c++20',str(source),'-o',binary],check=True)
        result = subprocess.run([binary,'11','1000','1961'],input='\n'.join(rows)+'\n',
                                text=True,capture_output=True,check=True)
    near = {line.split()[0]:list(map(int,line.split()[3:])) for line in result.stdout.splitlines()
            if line.split()[2] == '1'}
    assert len(near)==154
    return near


def find_cover(pool, s, t, diff, images, in_cube):
    # The original compatible cosets s,t cannot share a physical cube image.
    # Any pair of covering cubes must therefore use one cube through each.
    full = (1 << len(pool)) - 1
    def options(anchor):
        centers = diff[anchor,images]
        incidence = in_cube[diff[np.ix_(pool,centers)]]
        if len(pool) <= 62:
            masks = map(int,(1 << np.arange(len(pool),dtype=np.int64)) @ incidence)
        else:
            masks = (int.from_bytes(row,'little') for row in np.packbits(incidence.T,axis=1,bitorder='little'))
        return dict(zip(masks,map(int,centers)))
    first, second = options(s), options(t)
    for a, center_a in first.items():
        for b, center_b in second.items():
            if a | b == full:
                return [center_a,center_b]
    return None


def census(near,cases):
    diff = np.zeros((2401,2401),dtype=np.int16)
    for column in POINTS.T:
        diff = diff*7 + (column[:,None]-column)%7
    limits, sizes, joined = Counter(),Counter(),Counter()
    certificates = []
    hardest = None
    for chart, seed in near.items():
        checks = np.array(cases[int(chart)]['rows'], dtype=np.int16)
        bad = np.zeros(2401,dtype=bool)
        bad[(TRITS @ checks.T % 7) @ ENCODE] = True
        images = np.unique((CORNERS @ checks.T % 7) @ ENCODE)
        assert len(images) == 128
        in_cube = np.zeros(2401,dtype=bool)
        in_cube[images] = True
        conflicts = [(s,t) for s,t in combinations(seed,2) if bad[diff[s,t]]]
        assert len(conflicts)==1
        for omitted in conflicts[0]:
            code = [s for s in seed if s!=omitted]
            assert len(code)==len(set(code))==10
            assert not any(bad[diff[s,t]] for s,t in combinations(code,2))
            hits = bad[diff[:,code]]
            covers = []
            for i,j in combinations(range(10),2):
                kept = [k for k in range(10) if k not in (i,j)]
                pool = np.flatnonzero(~hits[:,kept].any(axis=1)).tolist()
                s,t = code[i],code[j]
                assert s in pool and t in pool
                sizes[len(pool)] += 1
                joined[int(np.count_nonzero(hits[pool,i] & hits[pool,j]))] += 1
                centers = find_cover(pool,s,t,diff,images,in_cube)
                assert centers is not None,(chart,omitted,s,t,pool)
                covers.append(centers)
                limits[2] += 1
                if hardest is None or len(pool)>len(hardest['pool']):
                    hardest = dict(chart=int(chart), omitted=omitted, pair=[s,t],pool=pool, centers=centers)
            certificates.append([int(chart),omitted,covers])
    assert sum(limits.values())==13860
    summary = dict(seeds=2*len(near),pairs=sum(limits.values()),cover_sizes=dict(limits),
                pool_size_histogram=dict(sorted(sizes.items())),
                joint_candidate_histogram=dict(sorted(joined.items())),largest_pool=hardest)
    return summary,certificates


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate-seeds',action='store_true')
    parser.add_argument('--write-results',action='store_true')
    args=parser.parse_args()
    cases=json.loads((PREVIOUS/'classes.json').read_text())
    seed_file=HERE/'seeds.json'
    if args.generate_seeds:
        near=generate_seeds(cases)
        seed_file.write_text(json.dumps(near,separators=(',',':'))+'\n')
    near=json.loads(seed_file.read_text())
    result,certificates=census(near,cases)
    products = {'results.json':json.dumps(result,indent=2)+'\n',
                'covers.jsonl':''.join(json.dumps(group,separators=(',',':'))+'\n' for group in certificates)}
    for name,encoded in products.items():
        if args.write_results: (HERE/name).write_text(encoded)
        else: assert (HERE/name).read_text()==encoded
    print(json.dumps(result))


if __name__=='__main__':
    main()
