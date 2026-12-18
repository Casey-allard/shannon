"""Recover the fiber graphs for the archived 367-word code on every one- or two-axis cut."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
import random


def close(x, y):
    return all((a-b) % 7 in (0,1,6) for a,b in zip(x,y,strict=True))


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def solve_mask(mask, neighbors):
    @lru_cache(None)
    def solve(live):
        if not live:
            return 0
        v = max(bits(live), key=lambda i: (neighbors[i] & live).bit_count())
        if not (neighbors[v]&live):
            return live
        free = live ^ (1<<v)
        take = (1<<v) | solve(free & ~neighbors[v])
        leave = solve(free)
        return max((take,leave),key=int.bit_count)
    return solve(mask)


def clique_cover_at_budget(mask, neighbors, target):
    # Partition by branching on the clique containing the first remaining vertex.
    @lru_cache(None)
    def ok(live,budget):
        if not live:
            return True
        if budget<=0:
            return False
        v = min(bits(live),key=lambda i:(neighbors[i]&live).bit_count())
        adjacent = list(bits(neighbors[v]&live))
        # A strong-power C7^2 clique fits in a 2-by-2 square.
        for count in range(min(3,len(adjacent)),-1,-1):
            for chosen in combinations(adjacent,count):
                if all(neighbors[a] & (1<<b) for a,b in combinations(chosen,2)):
                    clique=(1<<v)|sum(1<<i for i in chosen)
                    if ok(live^clique,budget-1):
                        return True
        return False
    return ok(mask,target)


def atlas(words, axes, seed):
    p=len(axes)
    d=len(words[0])-p
    centers=list(product(range(7),repeat=p))
    suffixes=list(product(range(7),repeat=d))
    pi={x:i for i,x in enumerate(centers)}
    si={x:i for i,x in enumerate(suffixes)}
    cells=[sum(1<<pi[tuple((v-e)%7 for v,e in zip(a,offset))] for offset in product(range(2),repeat=p)) for a in centers]
    hoods=[sum(1<<si[tuple((v+t)%7 for v,t in zip(x,shift))] for shift in product((-1,0,1),repeat=d)) for x in suffixes]
    neighbors=[sum(1<<j for j,s in enumerate(cells) if i!=j and s&c) for i,c in enumerate(cells)]
    bags=[0]*len(cells)
    other=[i for i in range(d+p) if i not in axes]
    for w in words:
        prefix=pi[tuple(w[i] for i in axes)]
        x=si[tuple(w[i] for i in other)]
        for z in bits(cells[prefix]):
            bags[z]|=1<<x
    rng=random.Random(seed)
    for i,bag in enumerate(bags):
        cover=0
        for x in bits(bag):
            assert not (hoods[x]&bag&~(1<<x))
            cover|=hoods[x]
        order=list(range(len(suffixes)));rng.shuffle(order)
        for x in order:
            if not (cover>>x)&1:
                bag|=1<<x;cover|=hoods[x]
        assert cover==(1<<len(suffixes))-1
        bags[i]=bag
    return cells,neighbors,bags,len(suffixes)


def run(words,axes,seed):
    cells,neighbors,bags,n=atlas(words,axes,seed)
    hist=Counter()
    masks=Counter()
    maxsum=0;defect=0;full=0;uncovered=[];large=0
    for x in range(n):
        signature=sum(1<<z for z,b in enumerate(bags) if b>>x&1)
        hist[signature]+=1
        allowed=sum(1<<i for i,c in enumerate(cells) if (signature&c)==c)
        masks[allowed]+=1
    for allowed,multiple in sorted(masks.items()):
        witness=solve_mask(allowed,neighbors)
        alpha=witness.bit_count()
        maxsum+=multiple*alpha;large=max(large,allowed.bit_count())
        full+=multiple*(allowed==(1<<len(cells))-1)
        if not clique_cover_at_budget(allowed,neighbors,alpha):
            uncovered.append({'mask':hex(allowed),'multiplicity':multiple,'alpha':alpha})
    if len(axes)==1:
        defect=sum(b.bit_count() for b in bags)-2*maxsum
    return {'axes':list(axes),'seed':seed,'packingSum':maxsum,'maxFiberVertices':large,
            'fullFibers':full,'notCliqueCoveredAtAlpha':uncovered,'oddDefect':defect,
            'signatureHistogram':dict(sorted(hist.items())) if len(axes)==1 else None}


def main():
    root=Path(__file__).resolve().parents[5]
    path=root/'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt'
    words=[tuple(map(int,line.split())) for line in path.read_text().splitlines() if line.strip()]
    assert len(words)==367 and all(not close(x,y) for x,y in combinations(words,2))
    results=[]
    for p in (1,2):
        for i,axes in enumerate(combinations(range(5),p)):
            r=run(words,axes,1729+i)
            print(axes,r['packingSum'],r['fullFibers'],r['oddDefect'],r['maxFiberVertices'],r['notCliqueCoveredAtAlpha'],flush=True)
            results.append(r)
    print(json.dumps(results,sort_keys=True))

if __name__=='__main__':
    main()
