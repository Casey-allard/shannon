import sys, os, json, itertools
sys.dont_write_bytecode=True
import numpy as np
N=7
def adj(u,v): return u==v or (u-v)%N in (1,N-1)
def P3(t): return adj(t[0],t[1]) and adj(t[0],t[2])
SUP=[t for t in itertools.product(range(N),repeat=3) if P3(t)]
DIAG=set((v,v,v) for v in range(N))
OFF=[t for t in SUP if t not in DIAG]
w4=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','c7-t-w4','outputs','p3_hitting_set.json')
d=json.load(open(w4)); Z=set(tuple(x) for x in d['Z'])
O=[t for t in OFF if t not in Z]
print('Z size',len(Z),'O size',len(O))
print('O sample',O[:25])
# build tensor support diag+O = 1
T=np.zeros((N,N,N),dtype=np.int64)
for v in range(N): T[v,v,v]=1
for t in O: T[t]=1
# exact ranks mod primes
def rank_mod(M,p):
    M=np.array(M,dtype=np.int64)%p
    rows,cols=M.shape; r=0
    for c in range(cols):
        piv=None
        for i in range(r,rows):
            if M[i,c]%p: piv=i;break
        if piv is None: continue
        M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,c])%p,p-2,p); M[r]=(M[r]*inv)%p
        for i in range(rows):
            if i!=r and M[i,c]%p: M[i]=(M[i]-M[i,c]*M[r])%p
        r+=1
        if r==rows: break
    return r
def flat_ranks(T,primes=(2,3,5,7,11,13,17,101,1000003)):
    out={}
    for p in primes:
        rs=[]
        for mode in range(3):
            M=np.moveaxis(T,mode,0).reshape(N,-1)
            rs.append(rank_mod(M,p))
        out[str(p)]=rs
    return out
print('flattening ranks:',flat_ranks(T))
# rank over Q via modular (if primes agree it's likely; large prime)
# counts of entries per mode
print('mode slices nonzero counts', [int(np.count_nonzero(T[i])) for i in range(N)][:7])
# support by orbit counts
def diff(t):
    def dd(u,v):
        r=(u-v)%N; return r if r<=3 else r-N
    return (dd(t[1],t[0]), dd(t[2],t[0]))
from collections import Counter
cnt=Counter(diff(t) for t in O)
print('O orbit counts',dict(cnt))
np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs','unsealed_support_T.npy'), T)
