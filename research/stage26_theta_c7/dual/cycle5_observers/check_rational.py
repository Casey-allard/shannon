"""Verify three-use bounds at 9/16 using all nine- and ten-word square bags."""
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WITNESS = [7,23,39,60,83,107,111,120,123,135,140,144,203,
           207,219,223,228,231,240,243,303,306,315,319,331,336]


def kernel(x, y):
    value = 1
    for a,b in zip(x,y,strict=True):
        delta = (a-b)%7
        if delta in (1,6): value *= 9
        elif delta == 0: value *= 16
        else: return 0
    return value


def square_bags(size):
    rows = [m for m in range(128) if not (m & (m>>1) or m&1 and m&64)]
    adjacent = {}
    for m in rows:
        neighborhood = m | (m<<1) | (m>>1) | ((m&1)<<6) | (m>>6)
        adjacent[m] = [s for s in rows if not s & neighborhood]

    @cache
    def completions(first,last,left,needed):
        if not left: return int(not needed and first in adjacent[last])
        if needed<0 or needed>3*left: return 0
        return sum(completions(first,m,left-1,needed-m.bit_count()) for m in adjacent[last])

    def visit(chosen,first,last,left,needed):
        if not left:
            yield chosen
            return
        for m in adjacent[last]:
            new_needed=needed-m.bit_count()
            if completions(first,m,left-1,new_needed):
                yield from visit(chosen | (m<<(7*(7-left))),first,m,left-1,new_needed)

    return {bag for m in rows if completions(m,m,6,size-m.bit_count())
            for bag in visit(m,m,m,6,size-m.bit_count())}


def symmetry_images():
    images=[]
    for a,b,s,t,swap in product((1,-1),(1,-1),range(7),range(7),(False,True)):
        bits=[]
        for x,y in product(range(7),repeat=2):
            i,j=(a*x+s)%7,(b*y+t)%7
            bits.append(1 << (7*j+i if swap else 7*i+j))
        images.append(bits)
    return images


def indices(mask):
    return [i for i in range(49) if mask & (1<<i)]


def slab_checks():
    points=list(product(range(7),repeat=2))
    weights=np.array([[kernel(x,y) for y in points] for x in points],dtype=np.int32)
    maps=symmetry_images()
    neighbors=defaultdict(set)
    for size,expected in [(10,980),(9,81095)]:
        pending=square_bags(size)
        assert len(pending)==expected
        coloring=np.array(list(product((0,1),repeat=size)),dtype=np.int32)
        minima = Counter()
        orbits=0
        while pending:
            bag=indices(next(iter(pending)))
            orbit={sum(p[i] for i in bag) for p in maps}
            assert orbit<=pending
            pending.difference_update(orbit)
            orbits+=1
            left=coloring @ weights[bag]
            right=(1-coloring) @ weights[bag]
            peak=np.maximum(16*left+9*right,9*left+16*right).max(axis=1)
            minima[int(peak.min())]+=1
            for row in coloring[peak<=4096]:
                outer=[i for i,flag in zip(bag,row,strict=True) if flag]
                middle=[i for i,flag in zip(bag,row,strict=True) if not flag]
                # Store all physical orientations so differently described middle layers align.
                for p in maps:
                    neighbors[sum(p[i] for i in middle)].add(sum(p[i] for i in outer))
        if size==10:
            assert orbits==3 and minima=={4329:3} and not neighbors
        else:
            assert orbits==219

    @cache
    def charge(m): return weights[indices(m),:].sum(axis=0)

    seen=set()
    tests=Counter()
    for middle,outers in neighbors.items():
        if middle in seen: continue
        indices_m=indices(middle)
        seen.update(sum(p[i] for i in indices_m) for p in maps)
        for left,right in product(outers,repeat=2):
            tests[len(indices_m)]+=1
            assert (9*charge(left)+16*charge(middle)+9*charge(right)).max()>4096
    assert sorted(tests.items())==[(1,4),(2,68),(3,81),(4,73),(5,37),(6,46),(7,6),(8,1)]
    print(f'Checked three maximum square classes, 219 nine-word square classes and {sum(tests.values())} ordered neighbor pairs.')


def main():
    slab_checks()
    sites=list(product(range(7),repeat=3))
    visible=[[(j,v) for j,y in enumerate(sites) if (v:=kernel(x,y))] for x in sites]
    def loads(code):
        values=[0]*343
        for i in code:
            for j,value in visible[i]: values[j]+=value
        return values

    values=loads(WITNESS)
    assert len(set(WITNESS))==len(WITNESS)==26
    assert all(values[i]==4096 for i in WITNESS)
    assert max(v for i,v in enumerate(values) if i not in WITNESS)==4050
    counts=Counter()
    orbit_file=HERE.parents[3]/'search/upper/c7_cube_33_orbits.txt'
    for row in orbit_file.read_text().splitlines():
        if not row or row.startswith('#'): continue
        _,_,_,*masks=row.split()
        code=[49*i+j for i,mask in enumerate(masks) for j in range(49) if int(mask,16)&(1<<j)]
        assert len(code)==33
        counts[sum(v>4096 for v in loads(code))]+=1
    assert (sum(counts.values()),min(counts),max(counts))==(1016,78,118)
    print('26-word cube peak is 4096/4096, or 4050/4096 off the code.')
    print('All 1,016 optimal physical cube classes overload, at 78 to 118 observers per representative.')


if __name__=='__main__':
    main()
