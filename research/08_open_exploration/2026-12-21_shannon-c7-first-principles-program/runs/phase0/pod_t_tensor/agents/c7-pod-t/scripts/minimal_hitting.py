import sys, os, json, itertools
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
N=7
def adj(u,v): return u==v or (u-v)%N in (1,N-1)
def P3(t): return adj(t[0],t[1]) and adj(t[0],t[2])
SUP=[t for t in itertools.product(range(N),repeat=3) if P3(t)]
DIAG=set((v,v,v) for v in range(N))
OFF=[t for t in SUP if t not in DIAG]
idx={t:i for i,t in enumerate(OFF)}
w4=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','c7-t-w4','outputs','p3_degeneration_matchings.json')
data=json.load(open(w4))
Ds=[[tuple(t) for t in D] for D in data['D']]
edges=[]
for D in Ds:
    e=frozenset(t for t in D if t not in DIAG)
    if e: edges.append(e)
uniq=sorted(set(edges), key=lambda e:(len(e),sorted(e)))
print('uniq hyperedges',len(uniq),'sizes',{k:sum(1 for e in uniq if len(e)==k) for k in (1,2,3,4)})
m=len(uniq); n=len(OFF)
A=lil_matrix((m,n))
for r,e in enumerate(uniq):
    for t in e: A[r,idx[t]]=1
A=A.tocsr()
res=milp(np.ones(n), constraints=LinearConstraint(A, np.ones(m), np.inf*np.ones(m)), integrality=np.ones(n), bounds=Bounds(0,1))
print('status',res.status,res.message,'min size',res.fun)
Z=[OFF[i] for i in range(n) if res.x[i]>0.5]
O=[t for t in OFF if t not in Z]
print('Z size',len(Z),'O size',len(O))
print('O=',O)
out=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs','minimal_hitting.json')
json.dump({'Z':[list(t) for t in Z],'O':[list(t) for t in O],'min_size':float(res.fun)},open(out,'w'))
# analyze tensor with support diag+O, all ones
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
T=np.zeros((N,N,N),dtype=np.int64)
for v in range(N): T[v,v,v]=1
for t in O: T[t]=1
for p in (2,3,5,7,11,13,17,101,1000003):
    rs=[rank_mod(np.moveaxis(T,mode,0).reshape(N,-1),p) for mode in range(3)]
    print('p',p,'ranks',rs)
