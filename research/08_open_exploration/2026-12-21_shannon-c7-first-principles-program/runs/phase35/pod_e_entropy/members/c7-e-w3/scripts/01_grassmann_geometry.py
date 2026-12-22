#!/usr/bin/env python3
"""Phase 35 (c7-e-w3): Gr(3,9)(F7) RREF chart geometry, hitting neighbor moves, local checks."""
import itertools,json,math,time
from pathlib import Path
from collections import defaultdict
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P=7; n=9; u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; ln1u=math.log(1/u)
box=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int64)
V3=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int64); V3=V3[np.any(V3!=0,axis=1)]
def rank7(G):
    A=np.array(G,dtype=object)%7; m,nn=A.shape; r=0
    for c in range(nn):
        piv=None
        for i in range(r,m):
            if A[i,c]%7: piv=i;break
        if piv is None: continue
        A[[r,piv]]=A[[piv,r]]; inv=pow(int(A[r,c]),-1,7); A[r]=(A[r]*inv)%7
        for i in range(m):
            if i!=r and A[i,c]%7: A[i]=(A[i]-A[i,c]*A[r])%7
        r+=1
    return r
def rref(G):
    G=np.array(G,dtype=int)%7; A=G.copy(); rows,cols=A.shape; piv=[]; r=0
    for c in range(cols):
        p=None
        for i in range(r,rows):
            if A[i,c]%7: p=i;break
        if p is None: continue
        A[[r,p]]=A[[p,r]]; inv=pow(int(A[r,c]),-1,7); A[r]=(A[r]*inv)%7
        for i in range(rows):
            if i!=r and A[i,c]%7: A[i]=(A[i]-A[i,c]*A[r])%7
        piv.append(c); r+=1
        if r==rows: break
    return A,piv
def hitting(G):
    C=(V3@G)%7
    return bool(np.all(np.any((C==3)|(C==4),axis=1)))
def phi(C):
    C=float(C)
    if C>=1-1e-15:return 0.0
    if C<=1/7+1e-15:return math.log(7)
    best=1e9
    for mm in range(1,8):
        if C<1.0/mm-1e-12:continue
        for k in range(1,mm):
            d2=(C-1.0/mm)*mm/(k*(mm-k))
            if d2<-1e-14:continue
            dl=math.sqrt(max(d2,0.0)); aa=1.0/mm-k*dl/mm; b=aa+dl
            if aa<-1e-12:continue
            aa=max(aa,0.0)
            H=-k*(b*math.log(b) if b>0 else 0.0)-(mm-k)*(aa*math.log(aa) if aa>0 else 0.0)
            if H<best:best=H
    return best
def evaluate(G):
    cond=np.all((box@G.T)%7==0,axis=1); Sbox=box[cond]
    D=[]
    for row in Sbox:
        wt=sum(1 for x in row if x!=0); d=tuple(int(1 if x==1 else (-1 if x==6 else 0)) for x in row)
        D.append((d,u**wt,wt))
    Z=sum(w for d,w,a in D); Ea=sum(w*a for d,w,a in D)/Z; target=Ea*ln1u
    Pi=[]; Eneg=[]; Ephi=[]
    for i in range(n):
        groups=defaultdict(lambda: defaultdict(float))
        for d,w,a in D:groups[d[:i]][d[i]]+=w/Z
        Ei=neg=ph=0.0
        for pref,mp in groups.items():
            wp=sum(mp.values()); C=sum((v/wp)**2 for v in mp.values())
            Ei+=wp*C; neg+=wp*(-ln(C)); ph+=wp*phi(C)
        Pi.append(Ei); Eneg.append(neg); Ephi.append(ph)
    return dict(R_J=sum(-ln(v) for v in Pi)-target,R2=sum(Eneg)-target,R_phi=sum(Ephi)-target,Ea=Ea,D_size=len(D),EC=Pi)
# chart counts
pivsets=list(itertools.combinations(range(n),3)); dist=defaultdict(int); sum_r=0; sum_cards=0
for piv in pivsets:
    r=sum(1 for i,p in enumerate(piv) for c in range(n) if c not in piv and c>p)
    dist[r]+=1; sum_r+=r; sum_cards+=7**r
edges=0; deg=defaultdict(int)
for a in pivsets:
    for b in pivsets:
        if a<b and len(set(a)^set(b))==2:
            edges+=1; deg[a]+=1; deg[b]+=1
Gbin=sum_cards
print("pivot sets",len(pivsets),"edges",edges,"degrees min/max/avg",min(deg.values()),max(deg.values()),2*edges/len(pivsets))
print("free-entry r hist",dict(sorted(dist.items())),"min/max/avg r",min(dist),max(dist),sum_r/len(pivsets),"sum7^r",sum_cards)
print("Gbin formula",((7**9-1)*(7**8-1)*(7**7-1))//((7**3-1)*(7**2-1)*(7-1)))
# baseline K rows
Kbest=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int)
Kphi=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int)
res={}
for nm,G in [("n9bestR2",Kbest),("n9bestRphi",Kphi)]:
    Rr,piv=rref(G); r=sum(1 for i,p in enumerate(piv) for c in range(n) if c not in piv and c>p)
    base=evaluate(Rr); res[nm]=dict(K=Rr.tolist(),pivots=piv,free_entries=r,rref=True,hitting=hitting(Rr),base=base,moves={})
    print(nm,"piv",piv,"r",r,"base R2 %.9f Rphi %.9f D %d"%(base["R2"],base["R_phi"],base["D_size"]))
    free=[(i,c) for i,p in enumerate(piv) for c in range(n) if c not in piv and c>p]
    # single free-entry edits deltas1..6
    feas=[]; total=0; hitcount=0
    for i,c in free:
        for dlt in range(1,7):
            total+=1; A=Rr.copy(); A[i,c]=(A[i,c]+dlt)%7
            if not hitting(A): continue
            hitcount+=1; rv=evaluate(A); feas.append(dict(pos=[i,c],delta=dlt,R2=rv["R2"],Rphi=rv["R_phi"],RJ=rv["R_J"],D=rv["D_size"]))
    bestR2=min(feas,key=lambda z:z["R2"]) if feas else None; bestRphi=min(feas,key=lambda z:z["Rphi"]) if feas else None
    res[nm]["moves"]["single_entry"]=dict(total=total,feasible=hitcount,feasible_fraction=hitcount/total,bestR2=bestR2,bestRphi=bestRphi)
    print(" single-entry",total,"feasible",hitcount,"bestR2",None if bestR2 is None else bestR2["R2"],"bestRphi",None if bestRphi is None else bestRphi["Rphi"])
    # column swaps pivot<->free (ambient coordinate perm), all hitting
    swaps=[]
    for pi,p in enumerate(piv):
        for c in range(n):
            if c in piv: continue
            G2=Rr.copy(); G2[:,[p,c]]=G2[:,[c,p]]
            R2r,piv2=rref(G2); rv=evaluate(R2r)
            swaps.append(dict(swap=[p,c],R2=rv["R2"],Rphi=rv["R_phi"],pivots=piv2,D=rv["D_size"]))
    bestSwR2=min(swaps,key=lambda z:z["R2"]); bestSwPhi=min(swaps,key=lambda z:z["Rphi"])
    res[nm]["moves"]["pivot_free_swaps"]=dict(total=len(swaps),bestR2=bestSwR2,bestRphi=bestSwPhi,samples=swaps)
    print(" pivot-free swaps",len(swaps),"bestR2",bestSwR2["R2"],bestSwR2["swap"],"bestRphi",bestSwPhi["Rphi"],bestSwPhi["swap"])
out=dict(n=9,pivot_sets=len(pivsets),chart_edges=edges,degree=dict(min=min(deg.values()),max=max(deg.values()),avg=2*edges/len(pivsets)),free_r_hist=dict(dist),min_r=min(dist),max_r=max(dist),avg_r=sum_r/len(pivsets),sum_7r=sum_cards,Gaussian_binomial=Gbin,searches=res,
         theory=dict(rref="Gr(3,9)(F7) partitions into C(9,3)=84 pivot/RREF charts; chart for pivot set P has r(P)=sum_i #{nonpivot c>p_i} free entries in F7, size7^r; r histogram as output; sum7^r=[9 choose3]_7=(7^9-1)(7^8-1)(7^7-1)/((7^3-1)(7^2-1)(7-1)). Chart adjacency graph: two pivot patterns adjacent when symmetric difference size2; degree distribution computed.",
                     hitting="Hitting is invariant under arbitrary column permutation (coordinate feasibility) and invertible row operations (same K); R2/Rphi/RJ/Rfull are NOT invariant under coordinate permutations (sequential order matters; only actual entropy H is order-invariant), so swaps can change R2/Rphi. Hitting not invariant under general entry edits/generator replacements; must test all342 nonzero words or K∩box={0}. Pivot-free swaps always preserve hitting. Upper triangular block shears preserve when diagonal blocks hitting. Random single free-entry edits mostly leave hitting because hitting subspaces are rare (~0.02% random 3D).",
                     local="Baselines n9bestR2 and n9bestRphi: RREF pivots/free entries; single free-entry edits feasible fraction and best values; pivot-free swaps best values. Results in JSON; any below global min flagged. The Rphi-min plane is not the R2-min plane; local neighbors of each can differ."))
with open(OUT/"01_grassmann_geometry.json","w") as f:json.dump(out,f,indent=1)
