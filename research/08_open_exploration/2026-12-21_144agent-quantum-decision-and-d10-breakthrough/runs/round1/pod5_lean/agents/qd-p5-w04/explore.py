import json, itertools, sys
from collections import defaultdict
seed = json.load(open("../../../../../seeds/d6_M1120.json"))
pts = [tuple(p) for p in seed["points"]]
M = len(pts); assert M == 1120 and seed["d"] == 6 and seed["claimed_M"] == 1120
assert len(set(pts)) == M
def cyc(a,b):
    d=(a-b)%7
    return min(d,7-d)
def close(a,b): return cyc(a,b)<2
# verify packing
conf=0
for i in range(M):
    for j in range(i+1,M):
        if all(close(pts[i][c],pts[j][c]) for c in range(6)):
            conf+=1
print("conflicts naive:",conf)
for k in [1,2,3,4,5]:
    buckets=defaultdict(list)
    for p in pts: buckets[p[:k]].append(p)
    bkeys=sorted(buckets)
    same=sum(len(v)*(len(v)-1)//2 for v in buckets.values())
    # bucket pair counts & candidate cross pairs
    bpair_cand=0; bpair_close=0; cand_cross=0
    for i in range(len(bkeys)):
        a=bkeys[i]; pa=buckets[a]
        for j in range(i+1,len(bkeys)):
            b=bkeys[j]
            if all(close(a[c],b[c]) for c in range(k)):
                bpair_close+=1
                cand_cross+=len(pa)*len(buckets[b])
    print(f"k={k} nonempty={len(bkeys)} maxsize={max(map(len,buckets.values()))} same={same} bucket_pairs_close={bpair_close} cand_cross={cand_cross} total_cand={same+cand_cross} all_bucket_pairs={len(bkeys)*(len(bkeys)-1)//2}")
