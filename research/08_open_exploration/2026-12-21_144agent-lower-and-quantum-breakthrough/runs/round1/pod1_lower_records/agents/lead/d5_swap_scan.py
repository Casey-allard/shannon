"""Exact release-k candidate scan for d5 M=367 seed: k=1 (1-for-2) and k=2 (2-for-3)."""
import json, itertools, random
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[5]
d=5
pts=[]
for line in (ROOT/"seeds"/"d5_M367.txt").read_text().splitlines():
    s=line.strip()
    if s and not s.startswith("#"): pts.append(tuple(int(x) for x in s.split()))
pts=set(pts); pts_list=sorted(pts)
offs=[o for o in itertools.product((-1,0,1),repeat=d) if any(o)]
def add(p,o): return tuple((p[i]+o[i])%7 for i in range(d))
# forbidden hit counts and blocker lists for all 16807 points
hits={}
blockers={}
allpts=list(itertools.product(range(7),repeat=d))
# fast: shifted occupancy dictionaries
for x in allpts:
    bl=[tuple((x[i]-o[i])%7 for i in range(d)) for o in offs]
    bs=[p for p in bl if p in pts]
    if bs:
        hits[x]=len(bs); blockers[x]=bs
    else:
        hits[x]=0; blockers[x]=[]
# candidates when releasing R: x not in pts (or x in R) with all blockers in R
def candidates(R):
    R=set(R)
    cand=[]
    for x,bs in blockers.items():
        if x in pts and x not in R: continue
        if all(b in R for b in bs):
            cand.append(x)
    return cand
# k=1
found1=[]
for p in pts_list:
    c=candidates([p])
    # pairs compatible
    for a,b in itertools.combinations(c,2):
        if any(min(abs(a[i]-b[i]),7-abs(a[i]-b[i]))>=2 for i in range(d)):
            found1.append((p,a,b)); break
print("1-for-2 improvements:", len(found1), found1[:5])
# k=2: enumerate pairs of points that are near each other (share a candidate) via blockers
cand_by_blocker={}
for x,bs in blockers.items():
    if len(bs)==2:
        cand_by_blocker.setdefault(tuple(sorted(bs)),[]).append(x)
print("candidate points with exactly 2 blockers:", sum(len(v) for v in cand_by_blocker.values()), "pairs:", len(cand_by_blocker))
# also candidates with 1 blocker (from k=1) count
single=[x for x,bs in blockers.items() if len(bs)==1]
print("candidates with exactly 1 blocker:", len(single))
# For each pair R with candidates, see if can choose 3 mutually compatible candidates
def mis_big_enough(c, need):
    # brute backtracking find independent set size >= need among candidates c (conflict if all diffs<=1)
    n=len(c)
    if n<need: return None
    # conflict bitmask: conflict iff every coord cyclic diff <=1
    compat=[[True]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            ok=any(min(abs(c[i][k]-c[j][k]),7-abs(c[i][k]-c[j][k]))>=2 for k in range(d))
            compat[i][j]=compat[j][i]=ok
    # order by compatibility degree
    order=sorted(range(n), key=lambda i: -sum(compat[i]))
    c=[c[i] for i in order]; n=len(c)
    compat=[[compat[order[i]][order[j]] for j in range(n)] for i in range(n)]
    def dfs(start, chosen):
        if len(chosen)>=need: return chosen[:]
        for i in range(start,n):
            if all(compat[i][j] for j in chosen):
                chosen.append(i)
                r=dfs(i+1, chosen)
                if r: return r
                chosen.pop()
        return None
    return dfs(0,[])
# k=2 scan over all pairs R that have at least one candidate with exactly 2 blockers + singles possibly
pairs=set()
for x,bs in blockers.items():
    if len(bs)==2: pairs.add(tuple(sorted(bs)))
# also pairs of blockers of points with >2? no, for release of 2 only candidates with blockers subset R.
# candidates with 1 blocker from single list contribute to any pair containing that blocker.
found2=[]
for R in sorted(pairs):
    c=candidates(R)
    if len(c)<3: continue
    r=mis_big_enough(c,3)
    if r:
        found2.append((R,[c[i] for i in r])); 
        if len(found2)<=5: print("2-for-3 improvement:", R, [c[i] for i in r])
print("2-for-3 release pairs scanned:", len(pairs), " improvements:", len(found2))
out={"d":5,"seed_M":367,"n_candidates_hit0":sum(1 for x in allpts if hits[x]==0),
     "n_candidates_hit1":len(single),"two_blocker_pairs":len(pairs),
     "improvements_1_for_2":len(found1),"improvements_2_for_3":len(found2),
     "examples_1_for_2":found1[:5],"examples_2_for_3":[ (list(map(list,R)), list(map(list,S))) for R,S in found2[:5]]}
(Path(__file__).parent/"d5_swap_scan_output.json").write_text(json.dumps(out,indent=2)+"\n")
print(json.dumps({k:v for k,v in out.items() if not k.startswith("examples")},indent=2))
