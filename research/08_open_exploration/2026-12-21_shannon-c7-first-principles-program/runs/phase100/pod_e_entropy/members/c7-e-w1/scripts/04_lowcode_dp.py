#!/usr/bin/env python3
"""DP over low-weight pair values to find minimum weighted nonzero codeword
t=Mw on pairs of D_B with wt<=6 (and check if any has cost < c=0.07)."""
import json,time,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEM=HERE.parent; RUNS=MEM.parents[3]
sys.path.insert(0,str(RUNS/'phase97/pod_e_entropy/members/c7-e-w1/scripts'))
import lib96 as L
U=float(L.U); OUT=MEM/'outputs'; rep=json.load(open(OUT/'01_build_B.json'))
INV=[0,1,4,5,2,3,6]
def rref(A):
    A=(np.asarray(A,dtype=np.int64)%7).copy(); M,d=A.shape; r=0; piv=[]
    for c in range(d):
        if r>=M: break
        nz=np.flatnonzero(A[r:,c])
        if len(nz)==0: continue
        p=r+int(nz[0])
        if p!=r: A[[r,p]]=A[[p,r]]
        inv=INV[int(A[r,c])]
        if inv!=1: A[r]=(A[r]*inv)%7
        rr=np.flatnonzero(A[:,c]); rr=rr[rr!=r]
        if len(rr): A[rr]=(A[rr]-A[rr,c,None]*A[r][None,:])%7
        piv.append(c); r+=1
    return A[:r],piv
def nullspace(A):
    # right nullspace of A (m x n)
    A=(np.asarray(A,dtype=np.int64)%7).copy(); m,n=A.shape
    R,piv=rref(A); free=[c for c in range(n) if c not in piv]
    B=np.zeros((len(free),n),dtype=np.int64)
    for k,f in enumerate(free):
        B[k,f]=1
        for i,p in enumerate(piv):
            B[k,p]=(-R[i,f])%7
    return B
def get_pairs(D,wt):
    nz=np.flatnonzero(wt>0); mp={tuple((D[i]%7).tolist()):int(i) for i in nz}
    pairs=[];used=set()
    for i in nz:
        if int(i) in used: continue
        j=mp[tuple(((-D[i])%7).tolist())]
        used.add(int(i));used.add(int(j));pairs.append((int(i),int(j),int(wt[i])))
    return pairs
c=0.07
report={}
for tag in ('n21','n24new','n30new'):
    t0=time.time()
    D=np.load(OUT/f'D_{tag}.npy').astype(np.int64)%7
    wt=np.load(OUT/f'wt_{tag}.npy').astype(np.int64)
    p=U**wt.astype(float); p/=p.sum(); d=rep[tag]['dimW']; z=D[:,rep[tag]['pivW']]%7
    pairs=get_pairs(D,wt)
    pairsL=[(a,b,w) for a,b,w in pairs if w<=6]
    masses=[float(p[a]+p[b]) for a,b,w in pairsL]
    M=z[[a for a,b,w in pairsL]]  # P x d
    r=len(rref(M)[1]); print(tag,'low pairs',len(pairsL),'rank',r,'ker dim',d-r,flush=True)
    # H rows = basis of left nullspace of M: h (P) with h M =0 -> M.T h=0
    Ht=nullspace(M.T); H=Ht%7  # k x P
    k=H.shape[0]; assert k==len(pairsL)-r
    # DP over coordinates; state syndrome tuple/base7 int? use tuple? encode syndrome as base7 int
    # syndrome = sum h_i * t_i in F7^k.
    pow7=7**np.arange(k,dtype=np.int64)
    def enc(v): return int(v@pow7)
    # residue vector h_i * t for t=1..6: store per i list of encoded syndromes
    Hc=[H[:,i].copy() for i in range(len(pairsL))]
    # DP min cost nonzero per syndrome
    nz={} # syndrome -> min cost
    for i in range(len(pairsL)):
        m=masses[i]; hi=Hc[i]
        new={}
        # carry existing with t_i=0
        for s,co in nz.items():
            if co<new.get(s,9): new[s]=co
        # existing plus t_i!=0
        for tval in range(1,7):
            add=(hi*tval)%7; e=enc(add)
            for s,co in nz.items():
                nc=co+m
                if nc>=c: continue
                ns=enc((np.array(np.unravel_index(s,(7,)*k)).reshape(-1)+add)%7) if False else None
                # decode s and add
                sv=np.empty(k,dtype=np.int64); tmp=s
                for j in range(k):
                    sv[j]=tmp%7; tmp//=7
                ns=enc((sv+add)%7)
                if nc<new.get(ns,9): new[ns]=nc
        # zero path -> nonzero at i
        for tval in range(1,7):
            if m>=c: continue
            add=(hi*tval)%7; e=enc(add)
            if m<new.get(e,9): new[e]=m
        nz=new
        print(tag,' i',i+1,'states',len(nz),'mincost',min(nz.values()) if nz else None,'sec',round(time.time()-t0,1),flush=True)
    mincod=nz.get(0,None)
    print(tag,'MIN nonzero low codeword cost',mincod,'#states',len(nz),'sec',round(time.time()-t0,2),flush=True)
    report[tag]=dict(P=len(pairsL),rank=int(r),kerdim=int(d-r),k=int(k),min_nonzero_low_cost=mincod,nz_states_end=len(nz),sec=round(time.time()-t0,2),masses=masses)
    (OUT/'04_lowcode_dp.json').write_text(json.dumps(report,indent=1))
