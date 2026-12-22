import sys, json, math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]/"phase99/pod_e_entropy/members/c7-e-w3/scripts"))
import w3_lib as L
u=1.0/(2.0*math.cos(math.pi/7.0))
cw0=[1,0,0,2,6,12,20,44,64,140,258,372,546,698,958,1374,1472,1058,510,156,28,2]
Z=sum(c*u**w for w,c in enumerate(cw0))
print("u",u,"Z",Z)
for w,c in enumerate(cw0[:14]):
    print(w,c, "pair mass", 2*u**w/Z if c else None)
# MITM rows
D,wt=L.coset_rows(0)
print("D shape",D.shape,"wt sum",wt.sum(), "hist ok", np.bincount(wt,minlength=22).tolist()==cw0)
# rank over F7
def rank7(M):
    M=np.array(M,dtype=np.int64)%7; r=0; piv=[]
    rows,cols=M.shape
    for c in range(cols):
        p=None
        for i in range(r,rows):
            if M[i,c]%7: p=i;break
        if p is None: continue
        M[[r,p]]=M[[p,r]]
        M[r]=(M[r]*pow(int(M[r,c]),5,7))%7
        for i in range(rows):
            if i!=r and M[i,c]%7:
                M[i]=(M[i]-M[i,c]*M[r])%7
        piv.append(c); r+=1
        if r==rows: break
    return r,piv
r,piv=rank7(D)
print("n21 span rank",r,"piv",piv)
# weight sorted basis
order=np.argsort(wt,kind='stable')
basis=[]; cur=np.zeros((0,D.shape[1]),dtype=np.int64)
def rank_increment(B,v):
    n=r if False else B.shape[0]
    # compute rank of stack
    return rank7(np.vstack([B,v[None,:]]))[0]
r=0
for idx in order:
    v=D[idx].astype(np.int64)
    nr=rank_increment(np.array(basis) if basis else np.zeros((0,D.shape[1]),dtype=np.int64),v)
    if nr>r:
        basis.append(v); r=nr
        print("add idx",idx,"wt",int(wt[idx]),"rank",r)
    if r==13: break
