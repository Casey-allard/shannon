#!/usr/bin/env python3
"""p100-w3: independent construction/statistics of D_B for B in {n21,n24new,n30new}.
Own MITM for n21 via phase99 w3 w3_lib (self-written prior W3 code), then explicit
union for n24new/n30new.  Outputs exact Z (Decimal), weight enumerators, ranks.
"""
import sys, json, math
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"; OUT.mkdir(parents=True,exist_ok=True)
sys.path.insert(0, str(HERE.parents[4]/"phase99/pod_e_entropy/members/c7-e-w3/scripts"))
import w3_lib as L
import importlib.util
# load K9 from phase95 w1 lib94_copy without running heavy code
spec=importlib.util.spec_from_file_location("lib94_copy", str(HERE.parents[4]/"phase95/pod_e_entropy/members/c7-e-w1/scripts/lib94_copy.py"))
lib94=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib94)
K21=L.K21.copy()%7; K3=np.array([[1,2,3]],dtype=np.int64); K9=np.array(lib94.K9,dtype=np.int64)%7
TSTAR=L.TSTAR
getcontext().prec=140
cos7=Decimal(2).sqrt() # placeholder
# high-precision u = 1/(2 cos(pi/7)) from w3_lib
C=L.dec_consts(130); uD=C["u"]; u=float(uD)

def rref_rank_piv(M):
    M=np.array(M,dtype=np.int64)%7; rows,cols=M.shape; r=0; piv=[]
    for c in range(cols):
        p=None
        for i in range(r,rows):
            if M[i,c]%7: p=i; break
        if p is None: continue
        M[[r,p]]=M[[p,r]]
        M[r]=(M[r]*pow(int(M[r,c]),5,7))%7
        for i in range(rows):
            if i!=r and M[i,c]%7:
                M[i]=(M[i]-M[i,c]*M[r])%7
        piv.append(c); r+=1
        if r==rows: break
    return r,piv,M

def check_kernel(D,K,name):
    # K (r x n), D (m x n)
    ok=bool(((D.astype(np.int64)@K.T)%7==0).all())
    return ok

def stats(D,wt,name,K):
    cw=np.bincount(wt,minlength=D.shape[1]+1)
    Zf=float((u**wt.astype(float)).sum())
    ZD=sum(Decimal(int(c))*uD**int(w) for w,c in enumerate(cw))
    r,piv,R=rref_rank_piv(D)
    out=dict(name=name,n=int(D.shape[1]),rows=int(D.shape[0]),rank=int(r),piv=[int(x) for x in piv],
             cw=[int(c) for c in cw], Z_float=Zf, Z_dec=str(ZD)[:110], kernel_ok=check_kernel(D,K,name))
    # greedy low-weight basis with rank by thresholds
    order=np.argsort(wt,kind='stable')
    # rank of rows with weight <= w for each w
    thr={}
    for w in range(D.shape[1]+1):
        sub=D[wt<=w]
        if len(sub)==0: continue
        rr,_ ,_=rref_rank_piv(sub)
        if w<=15 or rr==r: thr[str(w)]=(int(rr),int(len(sub)))
        if rr==r: break
    out["rank_by_weight"]=thr
    # greedy basis max weight
    cur=np.zeros((0,D.shape[1]),dtype=np.int64); rr=0; bws=[]; bids=[]
    for idx in order:
        v=D[idx].astype(np.int64)[None,:]
        nr,_,_=rref_rank_piv(np.vstack([cur,v]))
        if nr>rr:
            cur=np.vstack([cur,v]); rr=nr; bws.append(int(wt[idx])); bids.append(int(idx))
            if rr==r: break
    out["greedy_basis_weights"]=bws; out["greedy_basis_maxw"]=max(bws)
    out["pair_mass_by_w"]={str(w): (2*(u**w)/Zf) for w in range(D.shape[1]+1) if cw[w]>0}
    return out

# ---------- n21 D(0) from MITM
D21,wt21=L.coset_rows(0)
assert D21.shape==(7721,21)
# verify via direct kernel and weight hist from phase99
K21_r=K21
res={}
res["n21"]=stats(D21,wt21,"n21 D21(0)",K21)

# coset rows for c=1,6 (and 0) needed
cos={}
for c in [0,1,6]:
    Dc,wtc=L.coset_rows(c)
    cos[c]=(Dc,wtc)
    print("coset",c,"size",len(Dc),"wt hist",np.bincount(wtc,minlength=22).tolist())
    # verify K21 x = c tstar
    assert ((Dc.astype(np.int64)@K21.T - c*TSTAR[None,:])%7==0).all()

# ---------- D3 explicit
D3=[]
for a in range(-1,2):
    for b in range(-1,2):
        for cc in range(-1,2):
            y=np.array([a,b,cc],dtype=np.int64)
            if (y@K3.T)%7==0: D3.append(y)
D3=np.array(D3,dtype=np.int64)
w3=np.abs(D3).sum(1)
print("D3",D3.tolist(),"w",w3.tolist())
assert len(D3)==3
# ---------- n24new explicit
chunks=[]; wts=[]
for y,w_y in zip(D3,w3):
    c=int(y[0])  # y0 in {0,1,-1}
    Dc,wtc=cos[c%7]
    yy=np.broadcast_to(y,(len(Dc),3)).copy()
    chunks.append(np.hstack([yy,Dc])); wts.append(wtc+w_y)
D24=np.vstack(chunks).astype(np.int8); wt24=np.concatenate(wts)
# K24 = [[U,K21],[K3,0]] with U[:,0]=-tstar
U=np.zeros((7,3),dtype=np.int64); U[:,0]=(-TSTAR)%7
K24=np.vstack([np.hstack([U,K21]), np.hstack([K3,np.zeros((1,21),dtype=np.int64)])])%7
res["n24new"]=stats(D24,wt24,"n24new D_B",K24)
assert D24.shape==(22755,24)

# ---------- D9 explicit (direct 3^9)
D9=[]; 
for x in range(3**9):
    y=np.empty(9,dtype=np.int64); xx=x
    for j in range(9):
        y[j]=(xx%3)-1; xx//=3
    if np.all((y@K9.T)%7==0): D9.append(y)
D9=np.array(D9,dtype=np.int64); w9=np.abs(D9).sum(1)
print("D9 size",len(D9),"w hist",np.bincount(w9,minlength=10).tolist())
y5=D9[:,5]; print("y5 counts",np.bincount(y5+1,minlength=3).tolist())
assert len(D9)==47 and np.bincount(y5+1,minlength=3).tolist()==[18,11,18]
chunks=[]; wts=[]
for y,w_y in zip(D9,w9):
    c=int(y[5]); Dc,wtc=cos[c%7]
    yy=np.broadcast_to(y,(len(Dc),9)).copy()
    chunks.append(np.hstack([yy,Dc])); wts.append(wtc+w_y)
D30=np.vstack(chunks).astype(np.int8); wt30=np.concatenate(wts)
U9=np.zeros((7,9),dtype=np.int64); U9[:,5]=(-TSTAR)%7
K30=np.vstack([np.hstack([U9,K21]), np.hstack([K9,np.zeros((3,21),dtype=np.int64)])])%7
res["n30new"]=stats(D30,wt30,"n30new D_B",K30)
assert D30.shape==(355543,30)

res["constants"]={"u":str(uD)[:100],"u_float":u,"tstar":[int(v) for v in TSTAR],
  "K21":K21.tolist(),"K3":K3.tolist(),"K9":K9.tolist(),
  "K24":K24.tolist(),"K30":K30.tolist(),
  "D3_rows":D3.tolist(),"D3_weights":w3.tolist(),
  "D9_y5_counts":[int(v) for v in np.bincount(y5+1,minlength=3)]}
for k in ["n21","n24new","n30new"]:
    o=res[k]
    print("=== ",k,"rows",o["rows"],"rank",o["rank"],"Z",o["Z_float"],"kernel_ok",o["kernel_ok"])
    print("  cw nonzero:",[(w,int(c)) for w,c in enumerate(o["cw"]) if c])
    print("  rank_by_weight:",o["rank_by_weight"])
    print("  greedy maxw",o["greedy_basis_maxw"],"weights",o["greedy_basis_weights"])
(OUT/"01_B_stats.json").write_text(json.dumps(res,indent=1))
print("wrote",OUT/"01_B_stats.json")
