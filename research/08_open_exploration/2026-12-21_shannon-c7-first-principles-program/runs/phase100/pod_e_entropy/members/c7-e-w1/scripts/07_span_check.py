#!/usr/bin/env python3
"""Check W=span(D_B) vs ker K_B; explicit extra annihilator relations (PodV audit scope)."""
import json,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEM=HERE.parent; RUNS=MEM.parents[3]
sys.path.insert(0,str(RUNS/'phase97/pod_e_entropy/members/c7-e-w1/scripts'))
import lib96 as L
OUT=MEM/'outputs'; rep=json.load(open(OUT/'01_build_B.json'))
INV=[0,1,4,5,2,3,6]
def nullspace(A):
    A=(np.asarray(A,dtype=np.int64)%7).copy(); m,n=A.shape; r=0; piv=[]
    for c in range(n):
        if r>=m: break
        nz=np.flatnonzero(A[r:,c])
        if len(nz)==0: continue
        pr=r+int(nz[0])
        if pr!=r: A[[r,pr]]=A[[pr,r]]
        iv=INV[int(A[r,c])]; A[r]=(A[r]*iv)%7
        rr=np.flatnonzero(A[:,c]); rr=rr[rr!=r]
        if len(rr): A[rr]=(A[rr]-A[rr,c,None]*A[r][None,:])%7
        piv.append(c); r+=1
    free=[c for c in range(n) if c not in piv]
    B=np.zeros((len(free),n),dtype=np.int64)
    for k,f in enumerate(free):
        B[k,f]=1
        for i,p in enumerate(piv): B[k,p]=(-A[i,f])%7
    return B
out={}
for tag in ('n21','n24new','n30new'):
    D=np.load(OUT/f'D_{tag}.npy').astype(np.int64)%7
    K=np.load(OUT/f'K_{tag}.npy').astype(np.int64)%7
    n=D.shape[1]
    # Wperp = left nullspace of D (a with D a^T=0): nullspace of D (D is n? rows x n)
    Wp=nullspace(D)  # rows a length n
    rK,_=L.rank_rows(K); dimWp=Wp.shape[0]
    # rank of [K; Wp]
    stack=np.vstack([K,Wp]); rtot,_=L.rank_rows(stack)
    # extra relations: Wperp mod rowspace(K): expected dimWp-rK
    # choose independent subset of Wp not in rowspace K
    extra=[]
    cur=K.copy()
    for row in Wp:
        cand=np.vstack([cur,row[None,:]])
        rr,_=L.rank_rows(cand)
        if rr>cur.shape[0]:
            pass
        if rr>L.rank_rows(cur)[0]:
            extra.append(row.tolist()); cur=cand
    # verify each extra annihilates D and not in rowspace K
    for row in extra:
        assert np.all((D@np.array(row))%7==0)
    out[tag]=dict(n=n,rankK=int(rK),dimW=int(rep[tag]['dimW']),dimWperp=int(dimWp),
                  rank_stack=int(rtot),expected_dimWperp=int(n-rep[tag]['dimW']),
                  deficiency=int(dimWp-rK),extra_relations=extra,
                  D_size=int(len(D)))
    print(tag,out[tag],flush=True)
(OUT/'07_span_check.json').write_text(json.dumps(out,indent=1))
