import json, itertools
from collections import defaultdict
with open("../../../../../seeds/d6_M1120.json") as f:
    seed = json.load(f)
pts = [tuple(p) for p in seed["points"]]
def close(a,b):
    d=(a-b)%7
    return min(d,7-d)<2
for k in [3,4,5]:
    best=[]
    for sub in itertools.combinations(range(6),k):
        buckets=defaultdict(list)
        for p in pts: buckets[tuple(p[c] for c in sub)].append(p)
        bkeys=sorted(buckets)
        same=sum(len(v)*(len(v)-1)//2 for v in buckets.values())
        bp=0; cc=0
        for i in range(len(bkeys)):
            a=bkeys[i]; la=len(buckets[a])
            for j in range(i+1,len(bkeys)):
                b=bkeys[j]
                if all(close(a[t],b[t]) for t in range(k)):
                    bp+=1; cc+=la*len(buckets[b])
        best.append((same+cc, bp, same, len(bkeys), max(map(len,buckets.values())), sub, cc))
    best.sort()
    print(f"k={k} subsets sorted by candidate pairs:")
    for r in best[:6]: print("  total=%d bpair=%d same=%d nb=%d max=%d sub=%s cross=%d"%r)
