import json
from collections import defaultdict, Counter
W="../../../../round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
with open(W) as f: data=json.load(f)
pts=[tuple(p) for p in data["points"]]
b=defaultdict(list)
for p in pts: b[p[:5]].append(p[5:])
fib=defaultdict(list)
for x,ys in b.items(): fib[tuple(sorted(ys))].append(x)
fibs=sorted(fib.items(), key=lambda kv:-len(kv[0]))
Xs=[sorted(xs) for fy,xs in fibs]; Ys=[list(fy) for fy,xs in fibs]
def close(a,b,n=5):
    return all(min((a[t]-b[t])%7,(b[t]-a[t])%7)<2 for t in range(n))
# cross separation by single coordinate
print("cross pair separability:")
cnt_single_x=cnt_single_y=0
for i in range(9):
    for j in range(i+1,9):
        xsep=not any(close(a,b) for a in Xs[i] for b in Xs[j])
        ysep=not any(close(a,b) for a in Ys[i] for b in Ys[j])
        coords_x=[t for t in range(5) if all(min((a[t]-b[t])%7,(b[t]-a[t])%7)>=2 for a in Xs[i] for b in Xs[j])]
        coords_y=[t for t in range(5) if all(min((a[t]-b[t])%7,(b[t]-a[t])%7)>=2 for a in Ys[i] for b in Ys[j])]
        if xsep: cnt_single_x+=1
        if ysep: cnt_single_y+=1
        print(i,j,"xsep",xsep,"ysep",ysep,"singleX",coords_x,"singleY",coords_y)
print("counts single xsep,ysep",cnt_single_x,cnt_single_y)
# union of factor sets and relation to seeds d5 M367 / witness
allfac=set()
for s in Xs+Ys: allfac.update(s)
print("union of factor sets:",len(allfac))
# load d5 seed
try:
    d5=[]
    with open("../../../../../seeds/d5_M367.txt") as f:
        for line in f:
            line=line.strip()
            if not line or line.startswith('#'): continue
            parts=line.replace(',',' ').split()
            if len(parts)==5 and all(p.isdigit() for p in parts): d5.append(tuple(map(int,parts)))
    print("loaded d5 seed rows",len(d5), "sample",d5[:2])
    D=set(d5); print("allfac subset d5seed?",allfac<=D, "intersect",len(allfac&D))
except Exception as e: print("d5 load err",e)
# check if factor sets are translates of each other or of common set
def is_translate(A,B):
    # A = B + c mod7?
    if len(A)!=len(B): return None
    a0=A[0]
    for b0 in B:
        c=tuple((a0[t]-b0[t])%7 for t in range(5))
        if set(tuple((x[t]+c[t])%7 for t in range(5)) for x in B)==set(A): return c
    return None
print("translations among X sets:")
for i in range(9):
    for j in range(9):
        if i==j: continue
        t=is_translate(Xs[i],Xs[j])
        if t is not None: print(" X",i,"=",j,"+",t)
print("translations among Y sets:")
for i in range(9):
    for j in range(9):
        if i==j: continue
        t=is_translate(Ys[i],Ys[j])
        if t is not None: print(" Y",i,"=",j,"+",t)
# print factor set sample
print("X sizes",[len(x) for x in Xs]); print("Y sizes",[len(y) for y in Ys])
