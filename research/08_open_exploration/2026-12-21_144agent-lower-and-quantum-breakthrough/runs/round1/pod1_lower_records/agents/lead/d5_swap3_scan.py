"""Exact release-3 candidate scan for d5 M=367 seed: is there a 3-for-4 improvement?"""
import json, itertools
from pathlib import Path
from collections import defaultdict
ROOT = Path(__file__).resolve().parents[5]
d=5
pts=set()
for line in (ROOT/"seeds"/"d5_M367.txt").read_text().splitlines():
    s=line.strip()
    if s and not s.startswith("#"): pts.add(tuple(int(x) for x in s.split()))
offs=[o for o in itertools.product((-1,0,1),repeat=d) if any(o)]
by_bs=defaultdict(list)
allpts=itertools.product(range(7),repeat=d)
for x in allpts:
    if x in pts: continue
    bl=[tuple((x[i]-o[i])%7 for i in range(d)) for o in offs]
    bs=frozenset(p for p in bl if p in pts)
    if len(bs)<=3:
        by_bs[bs].append(x)
sizes=defaultdict(int)
for bs,v in by_bs.items(): sizes[len(bs)]+=len(v)
print("candidates by blocker count:", dict(sizes))
blk=list(pts)
# candidate release triples R: any triple that is a superset of >=1 blocker set
Rs=set()
for bs in by_bs:
    if len(bs)==3:
        Rs.add(tuple(sorted(bs)))
    elif len(bs)==2:
        a,b=sorted(bs)
        for c in blk:
            if c!=a and c!=b: Rs.add(tuple(sorted((a,b,c))))
    elif len(bs)==1:
        a=next(iter(bs))
        others=[p for p in blk if p!=a]
        for b,c in itertools.combinations(others,2):
            Rs.add(tuple(sorted((a,b,c))))
print("candidate release triples:", len(Rs))
def compatible(a,b): return any(min(abs(a[i]-b[i]),7-abs(a[i]-b[i]))>=2 for i in range(d))
def find_mis(pool, need):
    n=len(pool)
    if n<need: return None
    compat=[[True]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            ok=compatible(pool[i],pool[j]); compat[i][j]=compat[j][i]=ok
    order=sorted(range(n), key=lambda i:-sum(compat[i]))
    cp=[[compat[order[i]][order[j]] for j in range(n)] for i in range(n)]
    def dfs(start, chosen):
        if len(chosen)>=need: return chosen[:]
        for i in range(start,n):
            if all(cp[i][j] for j in chosen):
                chosen.append(i)
                r=dfs(i+1,chosen)
                if r: return r
                chosen.pop()
        return None
    return dfs(0,[])
found=[]; checked=0; ge4=0
for R in Rs:
    pool=[]
    # subsets of R of sizes 1..3
    for k in (1,2,3):
        for S in itertools.combinations(R,k):
            v=by_bs.get(frozenset(S))
            if v: pool.extend(v)
    if len(pool)<4: continue
    ge4+=1
    r=find_mis(pool,4)
    checked+=1
    if r:
        found.append((R,[pool[i] for i in r]))
        print("3-for-4 improvement:", R, [pool[i] for i in r])
print("triples with >=4 candidates:", ge4, "improvements:", len(found))
out={"d":5,"seed_M":367,"candidate_triples_enumerated":len(Rs),"triples_with_ge4_candidates":ge4,
     "improvements_3_for_4":len(found),
     "examples":[[list(map(list,R)),list(map(list,S))] for R,S in found[:10]]}
(Path(__file__).parent/"d5_swap3_scan_output.json").write_text(json.dumps(out,indent=2)+"\n")
