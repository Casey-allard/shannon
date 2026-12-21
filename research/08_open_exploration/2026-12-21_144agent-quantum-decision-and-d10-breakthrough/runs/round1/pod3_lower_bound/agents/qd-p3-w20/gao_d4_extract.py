#!/usr/bin/env python3
"""Census private pairs of the d=4 M=108 code A and extract Gao gadgets
(partial endpoint-disjoint private pairs + independent complementary transversals
+ auxiliary independent X avoiding Z=N(PH) cap N(PV)).  Evaluate heterogeneous
Gao profile product with the d=5 M=367 gadget (campaign seed profile
(367,4,367,349,9,9) and canonical PS profile (367,8,367,322,26,19)).
Exact integer arithmetic only.  Outputs gao_d4_report.json and gadget_d4.json.
"""
import numpy as np, itertools, json, os, time
W=os.path.dirname(os.path.abspath(__file__))
A=[tuple(int(t) for t in row) for row in np.load(W+"/A108.npy")]
Aset=set(A)
def cyc(a,b):
    d=abs(a-b); return min(d,7-d)
def conf(a,b): return all(cyc(a[i],b[i])<=1 for i in range(len(a)))
def independent(ps):
    ps=list(ps)
    for i in range(len(ps)):
        for j in range(i+1,len(ps)):
            if conf(ps[i],ps[j]): return False
    return True
def closed_neigh(pts):
    out=set()
    for p in pts:
        for off in itertools.product((-1,0,1),repeat=4):
            out.add(tuple((p[i]+off[i])%7 for i in range(4)))
    return out
# ---- exhaustive private pair census ----
pairs=[]
for x in itertools.product(range(7),repeat=4):
    if x in Aset: continue
    nb=[a for a in A if conf(x,a)]
    if len(nb)==1: pairs.append((nb[0],x))
assert len(pairs)==6, len(pairs)
print("A private pairs:",len(pairs),flush=True)
for r,q in pairs: print(" ",r,q,flush=True)
# ---- all partial orientations ----
valid=[]
for state in itertools.product((0,1,2), repeat=6):
    if all(s==0 for s in state): continue
    PH=[]; PV=[]
    for (r,q),s in zip(pairs,state):
        if s==1: PH.append(r); PV.append(q)
        elif s==2: PH.append(q); PV.append(r)
    if independent(PH) and independent(PV):
        valid.append((state,PH,PV))
full_valid=[v for v in valid if all(s!=0 for s in v[0])]
print("valid partial orientations:",len(valid),"out of",3**6-1,"; valid full-6:",len(full_valid),flush=True)
# ---- numpy vectorisation over all 2401 points and 2401 translations ----
pts=[(a,b,c,d) for a in range(7) for b in range(7) for c in range(7) for d in range(7)]
idx={p:i for i,p in enumerate(pts)}
N=len(pts)
T=np.zeros((N,N),dtype=np.int16)
for si,c in enumerate(pts):
    for a in A:
        T[si, idx[tuple((a[i]+c[i])%7 for i in range(4))]]=1
def mask(S):
    v=np.zeros(N,dtype=np.int16)
    for p in S: v[idx[p]]=1
    return v
results=[]
t0=time.time()
for state,PH,PV in valid:
    NH=closed_neigh(PH); NV=closed_neigh(PV)
    mH=mask(NH); mV=mask(NV); mZ=mask(NH & NV)
    cntH=T@mH; cntV=T@mV; cntZ=T@mZ
    cntZH=T@(mH&mZ); cntZV=T@(mV&mZ)
    for si,c in enumerate(pts):
        z=int(cntZ[si])
        s=108-z
        if s<=0: continue
        h=int(cntH[si])-int(cntZH[si])
        v=int(cntV[si])-int(cntZV[si])
        o=s-h-v
        if o<0: continue
        t=len(PH)
        a12=(108-t)*(367-4)+t*367+s*4
        a12c=(108-t)*(367-8)+t*367+s*8
        results.append((a12,a12c,s,t,o,h,v,state,c))
results.sort(reverse=True,key=lambda r:(r[0],r[1],r[2],r[3]))
print("evaluated",len(results),"candidate gadgets in",round(time.time()-t0,2),"s",flush=True)
print("top 15 by seed-d5 heterogeneous Gao size:",flush=True)
for r in results[:15]:
    print("  a12",r[0],"a12_canon",r[1],"profile(s,t,o,h,v)",r[2],r[3],r[4],r[5],r[6],"shift",r[8],"state",r[7],flush=True)
a12,a12c,s,t,o,h,v,state,c=results[0]
best=dict(state=list(state),t=t,s=s,o=o,h=h,v=v,shift=list(c),
          profile=[108,t,s,o,h,v],a12_seed_d5=a12,a12_canonical_PS=a12c)
report=dict(
  description="Gao gadget extraction on d=4 M=108 code A, heterogeneous profile product with d=5 M=367 gadgets; X candidates are all 2401 translations of A, trimmed to avoid Z",
  private_pairs=[[list(r),list(q)] for r,q in pairs],
  valid_partial_orientations=len(valid),
  valid_full_6_orientations=len(full_valid),
  n_shifts=len(pts),
  formula_seed_d5="a12=(108-t1)*(367-4)+t1*367+s1*4",
  formula_canonical_PS_d5="a12=(108-t1)*(367-8)+t1*367+s1*8",
  top_gadgets=[dict(state=list(r[7]),t=r[3],s=r[2],o=r[4],h=r[5],v=r[6],shift=list(r[8]),
                    profile=[108,r[3],r[2],r[4],r[5],r[6]],a12_seed_d5=r[0],a12_canonical_PS=r[1]) for r in results[:60]],
  best=best,
  ceiling_under_alpha4_108_alpha5_367="max a12 = 108*367 + 4*t1 (seed d5) <= 39636+24 = 39660; canonical t2=8 gives <=39684")
with open(W+"/gao_d4_report.json","w") as f: json.dump(report,f,indent=1)
# ---- save explicit gadget sets ----
PH=[];PV=[]
for (r,q),st in zip(pairs,state):
    if st==1: PH.append(r); PV.append(q)
    elif st==2: PH.append(q); PV.append(r)
Xc=[tuple((a[i]+c[i])%7 for i in range(4)) for a in A]
NH=closed_neigh(PH); NV=closed_neigh(PV); Z=NH & NV
X=[x for x in Xc if x not in Z]
XH=[x for x in X if x in NH]; XV=[x for x in X if x in NV]; X0=[x for x in X if x not in NH and x not in NV]
Rsel=[r for (r,q),st in zip(pairs,state) if st!=0]
Qsel=[q for (r,q),st in zip(pairs,state) if st!=0]
gad=dict(dimension=4,I=[list(a) for a in A],private_pairs_all=[[list(r),list(q)] for r,q in pairs],
         state=list(state),R=[list(x) for x in Rsel],Q=[list(x) for x in Qsel],
         P_H=[list(x) for x in PH],P_V=[list(x) for x in PV],shift=list(c),
         X=[list(x) for x in X],X0=[list(x) for x in X0],XH=[list(x) for x in XH],XV=[list(x) for x in XV],
         profile=best["profile"],a12_seed_d5=a12,a12_canonical_PS=a12c)
with open(W+"/gadget_d4.json","w") as f: json.dump(gad,f,indent=1)
print("BEST profile",best["profile"],"a12 seed-d5",a12,"a12 canonical-PS-d5",a12c,flush=True)
