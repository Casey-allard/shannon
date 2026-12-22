#!/usr/bin/env python3
"""p99-w2: exact rank and D-size validation for n42new(j42) and n63new(j42,j63)."""
import json, sys
from pathlib import Path
import numpy as np
sdir=Path(__file__).resolve().parent; W=sdir.parent; OUT=W/'outputs'
runs=sdir.parents[4]
P95W1=runs/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'
sys.path.insert(0,str(P95W1/'scripts'))
import lib95 as M
import lib94_copy as L
K21=L.K21_NP.astype(np.int64)
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
def code(vec):
    out=0
    for i in range(7): out += int(vec[i]%7)*(7**i)
    return out
def K_f2(KA,KB,tA,j):
    rA=KA.shape[0]; rB=KB.shape[0]; nB=KB.shape[1]; nA=KA.shape[1]
    K=np.zeros((rA+rB,nB+nA),dtype=np.int64)
    K[:rA,nB:]=KA%7
    K[rA:,:nB]=KB%7
    K[:rA,:nB]=0
    K[:rA,j]=(-tA)%7
    return K%7
def rref_rank(mat):
    A=(np.asarray(mat,dtype=np.int64)%7).copy()
    rows,cols=A.shape; r=0; piv=[]
    inv=np.array([0,1,4,5,2,3,6],dtype=np.int64)
    for c in range(cols):
        if r>=rows: break
        idx=np.flatnonzero(A[r:,c])
        if len(idx)==0: continue
        pr=r+int(idx[0]); A[[r,pr]]=A[[pr,r]]
        A[r]=(A[r]*int(inv[A[r,c]]))%7
        others=np.flatnonzero(A[:,c])
        others=others[others!=r]
        if len(others): A[others]=(A[others]-A[others,c,None]*A[r][None,:])%7
        piv.append(c); r+=1
    return r,piv
eng=L.N21CosetEngine()
cnt=np.zeros((7,21,3),dtype=np.int64) # v order 0,+1,-1
sizes=[]
D0rows,_=eng.coset(0)
for c in range(7):
    D,wt=eng.coset(int(code((c*tstar)%7)))
    sizes.append(len(D))
    for v,vi in ((0,0),(1,1),(-1,2)):
        cnt[c,:,vi]=(D==v).sum(axis=0)
print('n21 coset sizes 0,+t*,-t*',sizes[0],sizes[1],sizes[6])
# n21 rank
print('rank K21',rref_rank(K21)[0])
# D sizes n42 j all
n42={}
for j42 in range(21):
    K42=K_f2(K21,K21,tstar,j42)
    rk,_=rref_rank(K42)
    c0=int(cnt[0,j42,0]); cp=int(cnt[0,j42,1]); cm=int(cnt[0,j42,2])
    size=int(c0*sizes[0]+(cp+cm)*sizes[1])
    n42[j42]=dict(rank=int(rk),size=size,c0=c0,cp=cp,cm=cm)
    if j42 in (10,13): print('n42 j',j42,'rank',rk,'size',size)
print('phase97 n42 D_size 58460833 -> match j10',n42[10]['size']==58460833)
# count function for n42 codeword coset0 coord j63
def n42_counts(j42,j63):
    # counts of coordinate j63 over all n42 coset-0 codewords (z,x)
    if j63<21:
        out=np.zeros(3,dtype=np.int64)
        for v,vi in ((0,0),(1,1),(-1,2)):
            mask=D0rows[:,j63]==v
            # each z row contributes size21 of x-coset determined by z_j42
            zj=D0rows[mask,j42]
            out[vi]=int((zj==0).sum()*sizes[0]+(zj!=0).sum()*sizes[1])
        return out
    l=j63-21
    out=np.zeros(3,dtype=np.int64)
    for zw,vi_z,c in ((0,0,0),(1,1,1),(-1,2,6)):
        nz=int(cnt[0,j42,vi_z])
        out+=nz*cnt[c,l]
    return out
# validate count totals for n42
for j42 in (10,13):
    for j63 in (13,34):
        cc=n42_counts(j42,j63)
        assert int(cc.sum())==n42[j42]['size']//1 # expected total size42? Wait count over D42 codewords equals size42? yes D42 coset0 size
print('n42 counts total check vs size?',int(n42_counts(10,34).sum()),n42[10]['size'])
# n63 size formula
n63={}
for j42 in (10,13):
    K42=K_f2(K21,K21,tstar,j42)
    for j63 in (13,15,34):
        K63=K_f2(K21,K42,tstar,j63)
        rk,_=rref_rank(K63)
        cc=n42_counts(j42,j63)
        size=int(cc[0]*sizes[0]+(cc[1]+cc[2])*sizes[1])
        n63[f'{j42},{j63}']=dict(rank=int(rk),size=size,c0=int(cc[0]),cp=int(cc[1]),cm=int(cc[2]))
        print('n63',j42,j63,'rank',rk,'size',size,'c0,c+,c-',cc.tolist())
print('baseline j42=10,j63=34 expected 443581757513 -> match',n63['10,34']['size']==443581757513)
print('rank all n63',[v['rank'] for v in n63.values()],'n/3=21')
res=dict(n42=n42,n63=n63,n21_rank=7,n21_sizes=sizes,
         n42_j10_matches_phase97=bool(n42[10]['size']==58460833),
         n63_baseline_matches_phase97=bool(n63['10,34']['size']==443581757513))
(OUT/'11_exact_rank_D.json').write_text(json.dumps(res,indent=1))
