"""Independent full-coset packing census for two separated checksum layers."""

from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

PLANES = [(0,1,2,4,7,14,29), (0,1,2,4,7,15,29),
          (0,1,2,4,7,15,31), (0,1,2,7,10,19,31)]


def determinant(rows):
    a,b,c = rows.tolist()
    return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0])
            + a[2]*(b[0]*c[1]-b[1]*c[0])) % 7


def check_rows(plane):
    columns = np.array([[1,p//7,p%7] for p in plane],dtype=np.int16)
    # Subtract a unique combination of the planar checks to zero a pivot triple.
    pivots = next(triple for triple in reversed(list(combinations(range(7),3)))
                  if determinant(columns[list(triple)]))
    free = [i for i in range(7) if i not in pivots]
    extras = []
    for word in product(range(7),repeat=4):
        if next((v for v in reversed(word) if v),0) != 1:
            continue
        row = np.zeros(7,dtype=np.int16)
        row[free] = word
        extras.append(row)
    assert len(extras) == 400
    return columns, np.asarray(extras)


def has_clique(matrix, size):
    order = np.argsort(matrix.sum(axis=1),kind='stable')[::-1]
    matrix = matrix[order][:,order]
    graph = [int.from_bytes(row.tobytes(),'little')
             for row in np.packbits(matrix,axis=1,bitorder='little')]
    calls = 0

    def extend(candidates, needed):
        nonlocal calls
        calls += 1
        if needed == 1:
            return bool(candidates)
        if candidates.bit_count() < needed:
            return False
        # Every needed-clique must hit the residual after removing needed-1 independent sets.
        residual = candidates
        for _ in range(needed-1):
            available = residual
            while available:
                bit = available & -available
                vertex = bit.bit_length()-1
                residual ^= bit
                available &= ~bit & ~graph[vertex]
            if not residual:
                return False
        # Branch on the first residual vertex taken by the clique.
        while residual:
            bit = residual & -residual
            residual ^= bit
            candidates ^= bit
            if extend(candidates & graph[bit.bit_length()-1],needed-1):
                return True
        return False

    found = extend((1 << len(graph))-1,size)
    return found, calls


def census():
    ternary = np.array(list(product((0,1,-1),repeat=7)),dtype=np.int16)
    points = np.array(list(product([0,3],range(7),range(7),range(7))),dtype=np.int16)
    encode = np.array([343,49,7,1],dtype=np.int16)
    differences = np.mod(points[:,None,:]-points[None,:,:],7) @ encode
    summary = []
    for plane in PLANES:
        columns, extras = check_rows(plane)
        common = ((ternary @ columns) % 7) @ encode[:3]
        last = (ternary @ extras.T) % 7
        total_calls, largest = 0,0
        for i in range(len(extras)):
            image = common + last[:,i]
            assert np.count_nonzero(image==0)==1  # every individual coset is independent
            forbidden = np.zeros(2401,dtype=bool)
            forbidden[image] = True
            compatible_with_origin = np.flatnonzero(~forbidden[differences[0]])
            edges = ~forbidden[differences[np.ix_(compatible_with_origin,compatible_with_origin)]]
            found, branches = has_clique(edges,10)
            assert not found, (plane,i)
            total_calls += branches
            largest = max(largest,branches)
        summary.append({'plane':plane,'subcodes':len(extras),'eleven_cosets_possible':False,
                        'total_search_nodes':total_calls,'maximum_search_nodes':largest})
    return summary


def check_physical_projection():
    stage = Path(__file__).resolve().parents[2]
    rows = (stage/'primal/cycle3_wrappers/coset_3430.txt').read_text().splitlines()
    code = {tuple(map(int,row.split())) for row in rows}
    assert len(rows)==len(code)==3430
    assert all(len(w)==7 and all(0<=x<7 for x in w) for w in code)
    occupied = np.zeros((7,)*7,dtype=np.int16)
    words = np.array(sorted(code))
    occupied[tuple(words.T)] = 1
    counts = occupied.copy()
    for axis in range(7):
        counts = counts+np.roll(counts,1,axis)+np.roll(counts,-1,axis)
    assert np.all(counts[tuple(words.T)]==1)
    assert {sum(w)%7 for w in code}=={0,3}
    result = {}
    for erased in [1,2]:
        sizes = []
        for free in combinations(range(7),7-erased):
            sizes.append(len({tuple(w[i] for i in free) for w in code}))
        result[erased]=dict(sorted(Counter(sizes).items()))
    assert result=={1:{3430:7},2:{2744:2,3087:4,3430:15}}
    return result


if __name__=='__main__':
    print(json.dumps({'families':census(),'projection_size_histograms':check_physical_projection()},indent=2))
