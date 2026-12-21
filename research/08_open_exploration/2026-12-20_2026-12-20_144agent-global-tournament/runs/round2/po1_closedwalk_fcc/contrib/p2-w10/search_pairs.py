import sys, time, itertools, json
import numpy as np
from explore_closure import *

t0=time.time()
graphs=[]
for n in (2,3,4):
    for A in all_unlabeled_graphs(n):
        graphs.append((n,A))
print("graphs",len(graphs))
ext={}
for idx,(n,A) in enumerate(graphs):
    d=CData(A)
    pts=extreme_points(d, ndirs=120, seed=idx)
    ext[idx]=pts
    print(idx,"n",n,"edges",int(A.sum()//2),"extpts",len(pts),"w",np.round(d.w,4), flush=True)
print("ext time",time.time()-t0)

def test_pair(i,j,verbose=False):
    ni,Ai=graphs[i]; nj,Aj=graphs[j]
    if ni*nj>16: return None
    P=strong_product(Ai,Aj)
    best=(1.0,None,None,None)
    for bi,b in enumerate(ext[i]):
        for ci,c in enumerate(ext[j]):
            W=np.outer(b,c)
            val,supp=weighted_indep(P,W,need_support=True)
            if val>best[0]+1e-12:
                best=(val,bi,ci,supp)
            if val>1+1e-7:
                return (val,bi,ci,supp)
    return None

found=[]
count=0
for i in range(len(graphs)):
    for j in range(i,len(graphs)):
        ni,Ai=graphs[i]; nj,Aj=graphs[j]
        if ni*nj>16: continue
        count+=1
        r=test_pair(i,j)
        if r:
            val,bi,ci,supp=r
            print("VIOLATION pair",i,j,"n",ni,nj,"val",val,"bi",bi,"ci",ci,"supp",supp)
            print("  A=",Ai.astype(int).tolist())
            print("  B=",Aj.astype(int).tolist())
            print("  b=",ext[i][bi].tolist())
            print("  c=",ext[j][ci].tolist())
            found.append((i,j,val,bi,ci,supp))
            if len(found)>=5: break
    if len(found)>=5: break
print("tested pairs",count,"found",len(found),"time",time.time()-t0)
