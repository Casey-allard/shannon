import sys, time, json
sys.path.insert(0,'scripts')
import numpy as np
import n18_lib as L
K = np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
# timings
t=time.time()
for _ in range(50): L.hitting_bad(K)
print('hitting ms', (time.time()-t)/50*1000)
t=time.time()
for _ in range(50): D,w=L.buildD(K)
print('buildD ms', (time.time()-t)/50*1000)
t=time.time()
for _ in range(50): L.stats_from_D(D,w)
print('stats ms', (time.time()-t)/50*1000)
# A_j: words with forbidden hits among columns exactly {j} or none
V = ((L._CO.astype(np.int32) @ K) % 7)  # 117648 x 18
H = (V==3)|(V==4)
cnt = H.sum(axis=1)
print('coverage counts histogram', np.bincount(cnt))
print('total forbidden hits', H.sum(), 'A_j sizes', [int(((cnt==0)|((cnt==1)&H[:,j])).sum()) for j in range(18)])
# structure of A_0 vectors: check if subspace/affine?
A = L._CO[(cnt==0)|((cnt==1)&H[:,0])]
print('A0 shape', A.shape)
# check rank/span over F7 and whether closed under scaling: normalize
nz = A[np.any(A!=0,axis=1)]
print('A0 all nonzero?', len(nz)==len(A), 'zero in?', np.any(~np.any(A!=0,axis=1)))
# count lines: a and 2a etc
S=set(map(tuple,(A%7).astype(int)))
scales=[]
for a in A:
    m=0
    for k in range(1,7):
        if tuple((k*a%7).astype(int)) in S: m+=1
    scales.append(m)
print('scale orbit sizes hist', np.bincount(scales))
# check linear span dim and if affine subspace
def rank7(M):
    M=M.copy()%7; r=0
    for c in range(M.shape[1]):
        p=None
        for i in range(r,M.shape[0]):
            if M[i,c]%7: p=i;break
        if p is None: continue
        M[[r,p]]=M[[p,r]]; M[r]=M[r]*pow(int(M[r,c]),5,7)%7
        for i in range(M.shape[0]):
            if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
        r+=1
    return r
print('rank A0', rank7(A))
# single entry neighbors hitting survival
base_bad = L.hitting_bad(K)
surv=0; tot=0; changes={}
vals={}
for i in range(6):
    for j in range(18):
        for v in range(7):
            if v==K[i,j]: continue
            KK=K.copy(); KK[i,j]=v
            tot+=1
            rr=L.rref_mod7(KK)
            if rr is None: continue
            b=L.hitting_bad(rr[0])
            if b==0:
                surv+=1
                rec=L.evaluate(KK)
                changes[(i,j,v)]=rec['R_phi']
print('single-entry tot',tot,'hitting survivors',surv)
if changes:
    items=sorted(changes.items(), key=lambda kv: kv[1])
    for k,v in items[:15]: print(k, v)
    print('worst', items[-3:])
# neighbor distribution of R_phi
vals=np.array(list(changes.values()))
print('Rphi neighbor range', vals.min() if len(vals) else None, vals.max() if len(vals) else None, 'count', len(vals))
