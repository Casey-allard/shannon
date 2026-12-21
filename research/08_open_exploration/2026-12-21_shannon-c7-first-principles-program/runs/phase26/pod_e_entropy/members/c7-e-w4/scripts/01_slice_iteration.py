#!/usr/bin/env python3
"""Phase-26: universal X-slice superadditivity test: R_J(p) vs sum_a w_a R_J(p_a)
with u1 Gibbs kernel for arbitrary p; recursive iteration to n1 leaves, per-level
surpluses, equality families. Numeric/lab; no proof."""
import json, math, itertools, re
import numpy as np
from fractions import Fraction as Fr
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P0=RUNS/"phase0/pod_e_entropy/members/c7-e-w4/outputs"; P5=RUNS/"phase5/pod_e_entropy/members/c7-e-w4/outputs"; P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4/outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
_cache={}
def Wdense(n):
    if n in _cache: return _cache[n]
    W1=np.eye(7)+u1*A; W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    _cache[n]=W; return W
def stats(p,n):
    p=np.asarray(p,float); p=p/p.sum(); states=list(itertools.product(range(7),repeat=n)); NV=7**n
    W=Wdense(n)
    S=[i for i,v in enumerate(p) if v>1e-13]; P=p[S]; xs=[states[i] for i in S]; k=len(S)
    WS=W[np.ix_(S,S)]; m=float(P@WS@P); K=(P[None,:]*WS)/m
    # E[a]
    E=0.0
    for ii in range(k):
        for jj in range(k):
            a=0; ok=True
            for u,v in zip(xs[ii],xs[jj]):
                d=(u-v)%N
                if d in (1,6): a+=1
                elif d==0: pass
                else: ok=False; break
            if ok: E+=P[ii]*P[jj]*WS[ii,jj]*a
    E/=m; target=E*math.log(1/u1); EC=[]
    for i in range(n):
        e=0.0
        for xi in range(k):
            groups={}
            for yj in range(k):
                pref=xs[yj][:i]; arr=groups.get(pref)
                if arr is None: arr=np.zeros(7); groups[pref]=arr
                arr[xs[yj][i]]+=K[xi,yj]
            for pref,mass in groups.items():
                mm=float(mass.sum())
                if mm<=1e-15: continue
                q=mass/mm; C=float(np.sum(q*q)); e+=float(P[xi]*mm)*C
        EC.append(e)
    z=[1-x for x in EC]; B2=sum(zi+zi*zi/2 for zi in z)-target; RJ=sum(-math.log(x) for x in EC)-target
    return {"R_J":RJ,"B2":B2,"EC":EC,"E":E,"target":target,"m":m,"support_size":k}
def iteration(p,n):
    p=np.asarray(p,float); p/=p.sum(); root=stats(p,n)
    if n==1:
        return {"leaf_RJ":root["R_J"],"level_surplus":{},"root":root,"slices":[]}
    chunk=7**(n-1); slices=[]; w_rj=0.0; leaf=0.0; lev={}
    for a in range(7):
        sl=p[a*chunk:(a+1)*chunk]; w=float(sl.sum())
        if w<=1e-13: continue
        ps=sl/w; rr=iteration(ps,n-1)
        slices.append({"a":a,"w":w,"RJ":rr["root"]["R_J"],"leaf_RJ":rr["leaf_RJ"],"level_surplus":rr["level_surplus"]})
        w_rj+=w*rr["root"]["R_J"]; leaf+=w*rr["leaf_RJ"]
        for k,v in rr["level_surplus"].items(): lev[k]=lev.get(k,0.0)+w*v
    delta=root["R_J"]-w_rj
    lev[n]=delta
    return {"leaf_RJ":leaf,"level_surplus":lev,"root":root,"slices":slices,"surplus":delta,"weighted_slice_RJ":w_rj}
with open(P6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"])
def prod(*arrs):
    out=np.array([1.0])
    for a in arrs: out=np.kron(out,a)
    return out
pH=np.zeros(343)
for i,x in enumerate(itertools.product(range(7),repeat=3)):
    if (x[0]+2*x[1]+3*x[2])%7==0: pH[i]=1/49
# candidates all evaluated with u1 kernel (including s=.6 minimizers as arbitrary p)
def solve_support(S,s,n=3):
    W1=np.eye(7)+s*A; W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    k=len(S); WS=W[np.ix_(S,S)]; M=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    M[:k,:k]=WS; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); p=np.zeros(7**n); p[S]=np.clip(sol[:k],0,None); return p/p.sum()
ROOT=RUNS.parents[3]; txt=(ROOT/"research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md").read_text()
S65o=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
with open(P5/"exact_kkt_verify.json") as f: d5=json.load(f)
with open(P0/"n3_pstar_exact.json") as f: dp=json.load(f)
pstar=np.zeros(343); pstar[dp["support"]]=np.array([float(Fr(w)) for w in dp["weights"]])
with open(P0/"n2_exact.json") as f: d2=json.load(f)
for r in d2["results"]:
    if r["name"]=="n2_s_3over5":
        p20=np.zeros(49); p20[r["support"]]=np.array(r["weights_float"]); break
cands=[("p1 n1",p1,1),("p2 n2",p2,2),("p1^2 n2",prod(p1,p1),2),("p1^3 n3",prod(p1,p1,p1),3),("p1xp2 n3",prod(p1,p2),3),("H n3",pH,3),("uniform n2",np.ones(49)/49,2),("uniform n3",np.ones(343)/343,3),("S62 s=.6",solve_support(next(x["support"] for x in d5["n3"] if x["label"]=="S62"),.6),3),("S65orig s=.6",solve_support(S65o,.6),3),("p* s=.6",pstar,3),("Hdef s=.6",pH,3),("S20 s=.6",p20,2),("p1^4 n4",prod(p1,p1,p1,p1),4),("p2^2 n4",prod(p2,p2),4),("S20^2 n4",prod(p20,p20),4)]
rows=[]
for lab,p,n in cands:
    if n==4:
        # root distance only (slices n3 recursion maybe compute)
        rr=iteration(p,4)
    else: rr=iteration(p,n)
    rows.append({"label":lab,"n":n,"R_J":rr["root"]["R_J"],"target":rr["root"]["target"],"E":rr["root"]["E"],
                 "weighted_slice_RJ":rr.get("weighted_slice_RJ"),"surplus":rr.get("surplus",rr["root"]["R_J"]-rr.get("weighted_slice_RJ",0)),
                 "leaf_weighted_RJ":rr["leaf_RJ"],"level_surplus":rr["level_surplus"],"slices":[{k:v for k,v in s.items() if k!="level_surplus"} for s in rr.get("slices",[])]})
    print("%-16s n=%d RJ=%.8f surplus=%s leaf=%.8f levels=%s"%(lab,n,rr["root"]["R_J"],("%.8f"%rr["surplus"] if "surplus" in rr else "n/a"),rr["leaf_RJ"],{k:round(v,6) for k,v in rr["level_surplus"].items()}))
# random arbitrary distributions n2,n3 dense/sparse + n4 sparse; n1 random
rng=np.random.default_rng(20261230); random_rows=[]
for n,supp,maxn in [(1,7,200),(2,49,80),(3,343,15),(4,2401,12)]:
    for it in range(maxn):
        if n==4 or it%2==1:
            k=rng.integers(2,min(7**n,40)+1); idx=rng.choice(7**n,size=k,replace=False); p=np.zeros(7**n); p[idx]=rng.dirichlet(np.ones(k))
        else: p=rng.dirichlet(np.ones(7**n)*0.3)
        rr=iteration(p,n); row={"n":n,"kind":"sparse" if (n==4 or it%2==1) else "dense","R_J":rr["root"]["R_J"],"surplus":rr.get("surplus"),"leaf_RJ":rr["leaf_RJ"],"level_surplus":rr["level_surplus"],"support_size":int((p>1e-15).sum())}
        if rr.get("surplus") is not None and rr["surplus"]<-1e-8:
            row["p_nonzero_indices"]=np.where(p>0)[0].tolist(); row["p_nonzero_weights"]=p[p>0].tolist()
        random_rows.append(row)
mis=min((r for r in rows if r["n"]>=2),key=lambda r:r["surplus"])
minrand=min((r for r in random_rows if r["n"]>=2 and r["surplus"] is not None),key=lambda r:r["surplus"])
neg=[(r["label"],r["surplus"]) for r in rows if r["n"]>=2 and r["surplus"]<0]+[( ("rand%d"%i),r["surplus"]) for i,r in enumerate(random_rows) if r["surplus"] is not None and r["surplus"]<0]
out={"rows":rows,"random_rows":random_rows,"min_face_surplus":mis,"min_random_surplus":minrand,"negative_surpluses":neg,
     "note":"All evaluated at u1 kernel; numeric/lab; random arbitrary-p not exhaustive."}
with open(OUT/"slice_iteration.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("MIN face surplus",mis["label"],mis["surplus"]); print("MIN random surplus",minrand["surplus"],minrand["n"],minrand["kind"]); print("neg",neg)
