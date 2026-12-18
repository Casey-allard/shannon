"""Test every three-implant cluster whose union of displaced seed words could break the record."""
from itertools import combinations, product
import json
from pathlib import Path

from plant_pentagon import templates,close


def main():
    repo=Path(__file__).resolve().parents[5]
    seed=[tuple(map(int,line.split())) for line in
          (repo/'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt').read_text().splitlines() if line.strip()]
    patterns=templates()
    coordinates=list(product(range(7),repeat=3))
    suffixes=list(product(range(7),repeat=2))
    all_cheap = []
    for axes in combinations(range(5),3):
        rest=[i for i in range(5) if i not in axes]
        rows=[(tuple(w[i] for i in axes),tuple(w[i] for i in rest)) for w in seed]
        coll=[sum(1<<i for i,(a,_) in enumerate(rows) if close(x,a)) for x in coordinates]
        prefix=[coll[a]|coll[b]|coll[c]|coll[d]|coll[e] for a,b,c,d,e in patterns]
        cheap=[]
        for x in suffixes:
            near=sum(1<<i for i,(_,b) in enumerate(rows) if close(x,b))
            for j,conf in enumerate(prefix):
                damage=conf & near
                if damage.bit_count()<=6:
                    cheap.append((x,patterns[j],damage))
        for suffix, shape, damage in cheap:
            rows5 = []
            for index in shape:
                coordinates5 = [0]*5
                for i,v in zip(axes,coordinates[index]):
                    coordinates5[i] = v
                for i,v in zip(rest,suffix):
                    coordinates5[i] = v
                rows5.append(tuple(coordinates5))
            all_cheap.append((rows5,damage))
        links=[set() for _ in cheap]
        pairs=0
        for a,b in combinations(range(len(cheap)),2):
            x,ax,dx=cheap[a];y,ay,dy=cheap[b]
            if (dx|dy).bit_count()>6:
                continue
            if close(x,y) and any(close(coordinates[u],coordinates[v]) for u,v in product(ax,ay)):
                continue
            links[a].add(b)
            pairs+=1
        triples=0
        for a,neighbors in enumerate(links):
            for b in neighbors:
                for c in neighbors & links[b]:
                    if (cheap[a][2]|cheap[b][2]|cheap[c][2]).bit_count()<=6:
                        triples+=1
        print(axes, len(cheap),pairs,triples,flush=True)
    cheap_pairs = []
    for (rows1,d1),(rows2,d2) in combinations(all_cheap,2):
        if (d1|d2).bit_count() <= 6 and all(not close(x,y) for x,y in product(rows1,rows2)):
            cheap_pairs.append((rows1,rows2))
    print("all cuts",len(all_cheap),"compatible pairs with union damage at most six",len(cheap_pairs))
    assert not cheap_pairs


if __name__=='__main__':
    main()
