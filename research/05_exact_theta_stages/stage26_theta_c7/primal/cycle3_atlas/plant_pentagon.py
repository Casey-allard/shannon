"""Price single physical pentagon insertions in the archived five-coordinate code."""
from collections import Counter
from itertools import combinations, permutations, product
import json
from pathlib import Path

from check_fibers import close


def templates():
    centers = (0, 2, 4)
    pentagon = [tuple(0 if a == v else 2 if (a-v) % 5 in (1, 4) else 1
                      for a in centers) for v in range(5)]
    assert all(close(pentagon[i], pentagon[j]) == ((i-j)%5 in (0,2,3))
               for i in range(5) for j in range(5))
    patterns = set()
    for indices in permutations(range(3)):
        for signs in product((-1,1),repeat=3):
            shape = [tuple((s*x[j])%7 for s,j in zip(signs,indices)) for x in pentagon]
            for t in product(range(7), repeat=3):
                patterns.add(tuple(sorted(49*((x[0]+t[0])%7)+7*((x[1]+t[1])%7)+(x[2]+t[2])%7 for x in shape)))
    return sorted(patterns)


def main():
    repo = Path(__file__).resolve().parents[5]
    path = repo/'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt'
    seed = [tuple(map(int,s.split())) for s in path.read_text().splitlines() if s.strip()]
    patterns = templates()
    pre = list(product(range(7),repeat=3))
    suf = list(product(range(7),repeat=2))
    # Equal-size five-vertex fibers are C5, with alpha=2 and alpha(square)=5.
    out = []
    for axes in combinations(range(5),3):
        rest = [j for j in range(5) if j not in axes]
        rows = [(tuple(w[i] for i in axes),tuple(w[i] for i in rest)) for w in seed]
        overlaps = [sum(1<<i for i,(a,_) in enumerate(rows) if close(x,a)) for x in pre]
        union_masks = [overlaps[a]|overlaps[b]|overlaps[c]|overlaps[d]|overlaps[e] for a,b,c,d,e in patterns]
        counts = Counter()
        best = 368
        best_example = None
        for v in suf:
            mask = sum(1<<i for i,(_,b) in enumerate(rows) if close(b,v))
            damage,idx = min(((u&mask).bit_count(), n) for n,u in enumerate(union_masks))
            counts[damage]+=1
            if damage < best:
                best = damage
                best_example = {'suffix':v,'prefix':[pre[i] for i in patterns[idx]],
                                'removedRows':[i for i in range(len(seed)) if union_masks[idx]&mask&(1<<i)]}
        out.append({'axes':axes,'orbitSize':len(patterns),'bestDamage':best,
                    'bestDamageHistogram':dict(sorted(counts.items())),'example':best_example})
        print(axes,len(patterns),best,sorted(counts.items()),flush=True)
    print(json.dumps(out,sort_keys=True))


if __name__=='__main__':
    main()
