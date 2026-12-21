#!/usr/bin/env python3
"""Phase-11 task 1: target margin M(p)=sum_x p_x h_bin(p_x/m_n) - n Lambda_n ln(1/s)
and c_p=M/n for all known candidates; compare h1(t)=-t ln t vs h_bin."""
import json, math, itertools
import numpy as np
from fractions import Fraction as Fr
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
P0=RUNS/"phase0/pod_e_entropy/members/c7-e-w4/outputs"
P1=RUNS/"phase1/pod_e_entropy/members/c7-e-w4/outputs"
P5=RUNS/"phase5/pod_e_entropy/members/c7-e-w4/outputs"
P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4/outputs"
P7=RUNS/"phase7/pod_e_entropy/members/c7-e-w4/outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
_cache={}
def Wdense(s,n):
    W1=np.eye(7)+s*A; W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    return W
def Acdense(n):
    states=list(itertools.product(range(7),repeat=n)); Nn=7**n
    Ac=np.zeros((Nn,Nn),dtype=np.int8)
    for i,x in enumerate(states):
        for j,y in enumerate(states):
            a=0; ok=True
            for u,v in zip(x,y):
                d=(u-v)%N
                if d in (1,6): a+=1
                elif d==0: pass
                else: ok=False; break
            if ok: Ac[i,j]=a
    return Ac
def stats_p(p,n,s):
    key=(n,s)
    if key not in _cache: _cache[key]=(Wdense(s,n),Acdense(n))
    W,Ac=_cache[key]; p=np.asarray(p,float); p/=p.sum(); m=float(p@W@p)
    H=-sum(float(v)*math.log(float(v)) for v in p if v>1e-300)
    E=float(p@(W*Ac)@p)/m
    return {"m":m,"H":H,"E":E}
def hbin(t):
    if t<=0 or t>=1: return 0.0
    return -t*math.log(t)-(1-t)*math.log(1-t)
def h1(t): return -t*math.log(t) if t>0 else 0.0
def add(label,n,s,p,m,E,status):
    sval=u1 if s=="u1" else float(s)
    p=np.asarray(p,float); p=p/p.sum(); r=p/m
    hb=float(sum(pi*hbin(float(ri)) for pi,ri in zip(p,r) if pi>0))
    h1v=float(sum(pi*h1(float(ri)) for pi,ri in zip(p,r) if pi>0))
    E_ln=float(E)*math.log(1/sval)
    M=hb-E_ln; M1=h1v-E_ln
    rows.append({"label":label,"n":n,"s":s,"status":status,"m":m,"E":E,"H":H if False else None,
                 "sum_p_hbin":hb,"sum_p_h1":h1v,"E_ln_1overs":E_ln,"M_bin":M,"c_bin":M/n,
                 "M_h1":M1,"c_h1":M1/n,"M_bin_positive":bool(M>0),"M_h1_positive":bool(M1>0),
                 "r_min":float(r[p>0].min()) if np.any(p>0) else None,"r_max":float(r.max())})
rows=[]
s_p1=None;s_p2=None
# phase6 u1 products
with open(P6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"])
for lab,p,n in [("u1 p1",p1,1),("u1 p2",p2,2),("u1 p1xp1",np.kron(p1,p1),2),("u1 p1xp2",np.kron(p1,p2),3),("u1 p2xp2",np.kron(p2,p2),4),("u1 p1^3",np.kron(np.kron(p1,p1),p1),3),("u1 p1^2xp2",np.kron(np.kron(p1,p1),p2),4)]:
    st=stats_p(p,n,u1); add(lab,n,"u1",p,st["m"],st["E"],"global at u1 (known products)")
# uniform at u1 and s=.6 stationary reference
for s in [u1,.6]:
    for n in [1,2,3]:
        p=np.ones(7**n)/7**n; m=((1+2*s)/7)**n; E=n*2*s/(1+2*s)
        add("uniform n=%d s=%s"%(n,"u1" if s==u1 else ".6"),n,s if s==u1 else s,p,m,E,"stationary"+((" global at u1" if s==u1 else " non-global at .6")))
# H u1 and structured K^perp n4,n5,n6 via counts_a
with open(P7/"structured_subgroups.json") as f: d7=json.load(f)
for r in d7["subgroups"]:
    if r["n"] in (3,4,5,6):
        K=r["K"]; p=np.ones(K)/K; n=r["n"]; s=u1
        # construct p length 7^n to add; memory n6 2401 fine
        # for n6 direct sum HxH p is uniform product (same as uniform on K^perp)
        m=r["m"]; E=r["E"]
        add("u1 "+("H" if n==3 else ("Kperp n=%d"%n if n<6 else "HxH")),n,"u1",p,m,E,"global at u1 (structured)")
# n1 exact window
with open(P0/"n1_exact.json") as f: d=json.load(f)
for r in d["results"]:
    if 0.55<r["s_float"]<=.6000001:
        mm=r["minimizers"][0]; p=np.zeros(7); p[mm["support"]]=np.array(mm["weights_float"]); st=stats_p(p,1,r["s_float"])
        add("n1 s=%.2f"%r["s_float"],1,r["s_float"],p,st["m"],st["E"],"exact global")
# n2 exact window + S20 store
with open(P0/"n2_exact.json") as f: d=json.load(f)
for r in d["results"]:
    if 0.55<r["s_float"]<=.6000001:
        p=np.zeros(49); p[r["support"]]=np.array(r["weights_float"]); st=stats_p(p,2,r["s_float"])
        add("n2 s=%.3f"%r["s_float"],2,r["s_float"],p,st["m"],st["E"],"exact global")
        if r["name"]=="n2_s_3over5": add("n4 S20xS20 s=.60",4,.6,np.kron(p,p),st["m"]**2,2*st["E"],"product of exact n2 candidate")
# n3 p*
with open(P0/"n3_pstar_exact.json") as f: d=json.load(f)
p=np.zeros(343); p[d["support"]]=np.array([float(Fr(w)) for w in d["weights"]])
st=stats_p(p,3,.6); add("n3 p* s=.60",3,.6,p,st["m"],st["E"],"exact rational global candidate")
# reconstruct refined .56-.59, S62,S65
def solve_support(S,s):
    W=Wdense(s,3); k=len(S); WS=W[np.ix_(S,S)]; M=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    M[:k,:k]=WS; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); p=np.zeros(343); p[S]=sol[:k]; return p
with open(P1/"n3_refine.json") as f: d=json.load(f)
for r in d["rows"]:
    if r["s"]<.599999:
        p=solve_support(r["refined_support"],r["s"]); st=stats_p(p,3,r["s"])
        add("n3 refined s=%.2f"%r["s"],3,r["s"],p,st["m"],st["E"],"strict-local KKT candidate")
with open(P5/"exact_kkt_verify.json") as f: d5=json.load(f)
for r in d5["n3"]:
    if r["label"] in ("S62","S65"):
        p=solve_support(r["support"],.6); st=stats_p(p,3,.6)
        add("n3 "+r["label"]+" s=.60",3,.6,p,st["m"],st["E"],"exact strict-local KKT (not global)")
# pH at .6
states3=list(itertools.product(range(7),repeat=3)); Hidx=[i for i,x in enumerate(states3) if (x[0]+2*x[1]+3*x[2])%7==0]
pPH=np.zeros(343); pPH[Hidx]=1/49; st=stats_p(pPH,3,.6)
add("n3 pH s=.60",3,.6,pPH,st["m"],st["E"],"boundary KKT+SOSC non-global")
# outside crystals n2
with open(P1/"n2_crystal_exact.json") as f: d=json.load(f)
for r in d["results"]:
    p=np.zeros(49); p[r["support"]]=np.array(r["weights_float"]); st=stats_p(p,2,r["s_float"])
    add("n2 crystal s=%.2f"%r["s_float"],2,r["s_float"],p,st["m"],st["E"],"certified global OUTSIDE window")
# summarize
win=[r for r in rows if "OUTSIDE" not in r["status"]]
minM=min(win,key=lambda r:r["M_bin"]); minC=min(win,key=lambda r:r["c_bin"]); neg=[r["label"] for r in win if r["M_bin"]<=0]
res={"rows":rows,"n_window":len(win),"min_M_window":minM,"min_c_window":minC,
     "any_M_le_zero_window":bool(neg),"violating_window":neg,
     "M_bin_positive_all_window":all(r["M_bin"]>0 for r in win),
     "M_h1_positive_all_window":all(r["M_h1"]>0 for r in win),
     "M_h1_fails":[(r["label"],r["M_h1"]) for r in win if r["M_h1"]<=0],
     "note":"M=sum p h_bin(p/m)-E ln(1/s), c=M/n; h1=-t ln t is strictly weaker and fails at H per brief."}
with open(OUT/"M_table.json","w") as f: f.write(json.dumps(res,indent=2)+"\n")
print("window",len(win),"M_bin all positive",res["M_bin_positive_all_window"],"any M<=0",neg)
print("min M_bin",minM["label"],minM["M_bin"],"c",minM["c_bin"]); print("min c",minC["label"],minC["c_bin"])
print("M_h1 failures",len(res["M_h1_fails"]),res["M_h1_fails"][:10])
for r in sorted(win,key=lambda r:r["M_bin"])[:14]:
    print("%-28s n=%d s=%-4s M_bin=%.8f c_bin=%.8f M_h1=%.8f c_h1=%.8f"%(r["label"],r["n"],str(r["s"]),r["M_bin"],r["c_bin"],r["M_h1"],r["c_h1"]))
