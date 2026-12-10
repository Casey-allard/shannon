"""Test physical one-matching triangle replacements of ten-coset seeds."""
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ENC = np.array([343,49,7,1], dtype=np.int16)
TRITS = np.array(list(product((-1,0,1),repeat=7)), dtype=np.int16)
POINTS = np.array(list(product(range(7),repeat=4)), dtype=np.int16)


def check(cases, near):
    diff = np.zeros((2401,2401),dtype=np.int16)
    for column in POINTS.T:
        diff = diff*7 + (column[:,None]-column) % 7
    totals = Counter()
    sample = None
    uncovered = []
    for i, seed in near.items():
        checks = np.array(cases[i]['rows'], dtype=np.int16)
        image = (TRITS @ checks.T % 7) @ ENC
        count = np.bincount(image,minlength=2401)
        lift = np.zeros((2401,7),dtype=np.int16)
        lift[image] = TRITS
        binary_images = np.unique((np.asarray(list(product((0,1),repeat=7)),dtype=np.int16) @ checks.T % 7) @ ENC)
        in_cube = np.zeros(2401,dtype=bool)
        in_cube[binary_images] = True
        conflicts = [(j,k) for j,k in combinations(seed,2) if count[diff[j,k]]]
        assert len(conflicts)==1
        for omit in conflicts[0]:
            code = [j for j in seed if j!=omit]
            contact = count[diff[:,code]]
            unique = np.count_nonzero(contact,axis=1)==1
            unique[code] = False
            triangles = []
            for col,s in enumerate(code):
                private = np.flatnonzero(unique & (contact[:,col]>0))
                totals['private_vertices'] += len(private)
                pool = [s] + private.tolist()
                centers = diff[s,binary_images]
                if np.any(np.all(in_cube[diff[np.ix_(pool,centers)]],axis=0)):
                    totals['cube_covered_sites'] += 1
                else:
                    uncovered.append(dict(chart=i,seed=code,site=s,private=private.tolist()))
                totals['sites'] += 1
                for u,v in combinations(private,2):
                    delta = [diff[u,s],diff[v,u],diff[s,v]]
                    if not count[delta[1]]:
                        continue
                    totals['triangles'] += 1
                    if any(count[z]!=1 for z in delta):
                        continue
                    totals['unique_triangles'] += 1
                    holonomy = lift[delta].sum(axis=0) % 7
                    if np.any(holonomy):
                        triangles.append((s,int(u),int(v)))
                        totals['nonzero_triangles'] += 1
                        if sample is None:
                            sample = dict(chart=i,seed=code,triangle=triangles[-1],holonomy=holonomy.tolist())
            if triangles:
                totals['seeds_with_triangles'] += 1
            for (s,u,v),(t,x,y) in combinations(triangles,2):
                if s==t or np.any(count[diff[np.ix_([u,v],[x,y])]]):
                    continue
                totals['separated_pairs'] += 1
                if totals['separated_pairs']==1:
                    print('POSITIVE', i, code, [s,u,v], [t,x,y], flush=True)
        totals['ten_coset_seeds'] += 2
    return dict(counts=dict(totals), first_triangle=sample, uncovered_sites=uncovered)


if __name__=='__main__':
    import sys
    near={int(line.split()[0]):list(map(int,line.split()[3:])) for line in sys.stdin if line.split()[2]=='1'}
    print(json.dumps(check(json.loads((HERE/'classes.json').read_text()),near),indent=2))
