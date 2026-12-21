import math, random, itertools, numpy as np
from vbp_core import *
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); th2=theta*theta
V2,A2=conflict_matrix(2)
def build_system(blocks):
    """blocks: list of lists of vertex indices (pairwise disjoint independent sets)"""
    s=len(blocks); w=[len(b) for b in blocks]
    C=np.zeros((s,s),dtype=bool)
    for i in range(s):
        C[i,i]=True
        for j in range(i+1,s):
            val=any(A2[x,y] for x in blocks[i] for y in blocks[j])
            C[i,j]=C[j,i]=val
    return w,C
def system_theta(blocks):
    w,C=build_system(blocks)
    e=[(i,j) for i in range(len(blocks)) for j in range(i+1,len(blocks)) if C[i,j]]
    val,st,_=theta_w(w,e)
    return val,w,C

allv=[[i] for i in range(49)]
val,w,C=system_theta(allv)
print("singletons full: theta=",val,"sqrt=",math.sqrt(val),"theta^2=",th2)
# subset of 48
val48=system_theta(allv[:48])[0]
print("48 singletons: theta=",val48,"<th2",val48<th2)
# merge random nonadjacent pairs
random.seed(1)
nonadj=[(i,j) for i in range(49) for j in range(i+1,49) if not A2[i,j]]
print("nonadjacent pairs:",len(nonadj))
vals=[]
for _ in range(12):
    i,j=random.choice(nonadj)
    blocks=[[k] for k in range(49) if k not in (i,j)]+[[i,j]]
    val=system_theta(blocks)[0]
    vals.append(val)
    print(f"merge pair ({i},{j}): theta={val:.10f} sqrt={math.sqrt(val):.10f} diff th2={val-th2:+.3e}")
print("max merged pair theta=",max(vals))
# merge an entire independent 10-code (from earlier probe code)
code=[(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)]
_v2,_=conflict_matrix(2)
ci=[V2.index(c) for c in code]
blocks=[[k] for k in range(49) if k not in ci]+[ci]
val=system_theta(blocks)[0]
print("merge 10-code into one block: theta=",val,"sqrt=",math.sqrt(val))
# merge independent pair inside a 10-code
i,j=ci[0],ci[1]
blocks=[[k] for k in range(49) if k not in (i,j)]+[[i,j]]
print("merge two from 10-code: theta=",system_theta(blocks)[0])
# merge a 3-,4-,5-independent subset from code
for t in [3,4,5,7,10]:
    merged=ci[:t]
    blocks=[[k] for k in range(49) if k not in merged]+[merged]
    val=system_theta(blocks)[0]
    print(f"merge {t}-subset of code: theta={val:.10f} sqrt={math.sqrt(val):.10f}")
