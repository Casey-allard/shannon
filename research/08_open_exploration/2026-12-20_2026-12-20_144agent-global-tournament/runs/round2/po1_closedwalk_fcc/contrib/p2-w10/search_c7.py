import sys,time
import numpy as np
from explore_closure import *

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n):
        A[i,(i+1)%n]=True; A[i,(i-1)%n]=True
    return A

def petersen():
    A=np.zeros((10,10),dtype=bool)
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=True
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=True
        A[i,5+i]=A[5+i,i]=True
    return A

A7=cycle(7)
d7=CData(A7)
print("C7 w",d7.w[0],"cliques",len(d7.cliques),"mis",len(d7.mis))
t=time.time(); pts7=extreme_points(d7,ndirs=400,seed=1); print("C7 ext pts",len(pts7),"time",time.time()-t)
# cluster printed
for p in pts7[:40]:
    print(np.round(p,6), "supp",tuple(np.where(p>1e-7)[0]), "min",p.min())
# test C7 x small graphs
small=[]
for n in (2,3,4):
    for A in all_unlabeled_graphs(n): small.append(A)
# include C7 and C5
small += [cycle(5), A7]
t0=time.time()
found=0
for idx,A in enumerate(small):
    d=CData(A)
    nd = 150 if A.shape[0]>=5 else 100
    pts=extreme_points(d,ndirs=nd,seed=10+idx)
    P=strong_product(A7,A)
    for bi,b in enumerate(pts7):
        for ci,c in enumerate(pts):
            W=np.outer(b,c)
            val,supp=weighted_indep(P,W,need_support=True)
            if val>1+1e-7:
                print("VIOLATION C7 x graph",idx,"n",A.shape[0],"val",val,"supp",supp)
                print("  A=",A.astype(int).tolist())
                print("  b=",b.tolist())
                print("  c=",c.tolist())
                found+=1; break
        if found: break
    print("done graph",idx,"n",A.shape[0],"ext",len(pts),"found",found,"time",time.time()-t0, flush=True)
    if found: break
print("total found",found)
