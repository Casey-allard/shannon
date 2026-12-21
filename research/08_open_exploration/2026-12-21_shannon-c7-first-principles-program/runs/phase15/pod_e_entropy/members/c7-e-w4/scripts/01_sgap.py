#!/usr/bin/env python3
"""Phase-15: a-distribution, support bound E[L(a)] (L=log C(n,a)+a ln2),
mu=E[a], Lambda=mu/n, target=mu ln(1/s), Sgap=E L - target; test Sgap>=kappa*mu."""
import json, math, itertools, re
import numpy as np
from fractions import Fraction as Fr
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P0=RUNS/"phase0/pod_e_entropy/members/c7-e-w4/outputs"; P5=RUNS/"phase5/pod_e_entropy/members/c7-e-w4/outputs"; P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4/outputs"; P7=RUNS/"phase7/pod_e_entropy/members/c7-e-w4/outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); kappa=math.log(2*u1)
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
_c={}
def Wdense(n,s):
    key=(n,s)
    if key in _c: return _c[key]
    W1=np.eye(7)+s*A; W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    _c[key]=W; return W
def Acdense(n):
    key=('A',n)
    if key in _c: return _c[key]
    states=list(itertools.product(range(7),repeat=n)); NV=7**n; Ac=np.zeros((NV,NV),dtype=np.int8)
    for i,x in enumerate(states):
        for j,y in enumerate(states):
            a=0; ok=True
            for u,v in zip(x,y):
                d=(u-v)%N
                if d in (1,6): a+=1
                elif d==0: pass
                else: ok=False; break
            if ok: Ac[i,j]=a
    _c[key]=Ac; return Ac
def dist_from_p(p,n,s):
    p=np.asarray(p,float); p/=p.sum(); W=Wdense(n,s); Ac=Acdense(n)
    S=np.where(p>1e-13)[0]; P=p[S]; WS=W[np.ix_(S,S)]; m=float(P@WS@P)
    AAS=Ac[np.ix_(S,S)].astype(float)
    qa={}
    # q weights for pairs in support with W>0
    M=(P[:,None]*P[None,:]*WS)/m
    for a in range(n+1):
        mask=Ac[np.ix_(S,S)]==a
        w=float(M[mask].sum())
        if w>1e-15: qa[a]=w
    return qa
def convolve(d1,d2):
    out={}
    for a,pa in d1.items():
        for b,pb in d2.items():
            out[a+b]=out.get(a+b,0.0)+pa*pb
    return out
def Lval(n,a): return math.log(math.comb(n,a))+a*math.log(2)
rows=[]
def add(label,n,s,qa,note=""):
    tot=sum(qa.values()); qa={a:v/tot for a,v in qa.items() if v>1e-15}
    mu=sum(a*v for a,v in qa.items()); EL=sum(Lval(n,a)*v for a,v in qa.items())
    target=mu*math.log(1/s); Sgap=EL-target; Lam=mu/n
    row={"label":label,"n":n,"s":s,"a_dist":{str(a):v for a,v in sorted(qa.items())},"mu":mu,"Lambda":Lam,
         "E_L":EL,"target_mu_ln1overs":target,"Sgap":Sgap,"c_Sgap":Sgap/n,"kappa":kappa,"kappa_mu":kappa*mu,
         "Sgap_minus_kappa_mu":Sgap-kappa*mu,"Sgap_ge_kappa_mu":bool(Sgap>=kappa*mu-1e-12),
         "equality_kappa":bool(abs(Sgap-kappa*mu)<1e-10),"endpoint_a_only":bool(all(a in (0,n) for a in qa)),"note":note}
    rows.append(row); return row
# load arrays
with open(P6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"])
pH=np.zeros(343)
for i,x in enumerate(itertools.product(range(7),repeat=3)):
    if (x[0]+2*x[1]+3*x[2])%7==0: pH[i]=1/49
def prod(*arrs):
    out=np.array([1.0])
    for a in arrs: out=np.kron(out,a)
    return out
d={}
def getdist(label,n,s,p):
    if label not in d: d[label]=dist_from_p(p,n,s)
    return d[label]
dp1=getdist("p1",1,u1,p1); dp2=getdist("p2",2,u1,p2); dH=getdist("H",3,u1,pH)
# u1 candidates
add("p1 n1 u1",1,u1,dp1,"u1 face vertex/global")
add("p2 n2 u1",2,u1,dp2,"u1 face vertex/global")
add("p1^2 n2 u1",2,u1,convolve(dp1,dp1),"product")
add("p1^3 n3 u1",3,u1,convolve(dp1,convolve(dp1,dp1)),"product")
add("p1xp2 n3 u1",3,u1,convolve(dp1,dp2),"product")
add("H n3 u1",3,u1,dH,"u1 hyperplane global")
add("HxH n6 u1",6,u1,convolve(dH,dH),"direct sum product")
add("p1^4 n4 u1",4,u1,convolve(dp1,convolve(dp1,convolve(dp1,dp1))),"product")
add("p1^5 n5 u1",5,u1,convolve(dp1,convolve(dp1,convolve(dp1,convolve(dp1,dp1)))),"product")
add("p1^2xp2 n4 u1",4,u1,convolve(convolve(dp1,dp1),dp2),"product")
add("p2^2 n4 u1",4,u1,convolve(dp2,dp2),"product")
for n in [1,2,3]:
    p=np.ones(7**n)/7**n; add("uniform n%d u1"%n,n,u1,dist_from_p(p,n,u1),"u1 face/global")
# Kperp n4 from phase7 counts
with open(P7/"structured_subgroups.json") as f: d7=json.load(f)
for r in d7["subgroups"]:
    if r["n"]==4:
        qa={}
        for a,cnt in r["counts_a"].items():
            aa=int(a); cnt=int(cnt); w=cnt*(u1**aa)/(r["K"]*r["K"]*r["m"])
            if w>1e-15: qa[aa]=w
        add("Kperp n4 u1",4,u1,qa,"linear subgroup global")
# s=.6 candidates
def solve_support(S,s,n=3):
    W=Wdense(n,s); k=len(S); WS=W[np.ix_(S,S)]; M=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    M[:k,:k]=WS; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); p=np.zeros(7**n); p[S]=np.clip(sol[:k],0,None); return p/p.sum()
with open(P5/"exact_kkt_verify.json") as f: d5=json.load(f)
for r in d5["n3"]:
    if r["label"] in ("S62","S65"):
        p=solve_support(r["support"],.6); add("n3 %s-search s=.6"%r["label"],3,.6,dist_from_p(p,3,.6),"s=.6 exact strict-local KKT (phase5 search support)")
# original S65 from W6_C1
ROOT=RUNS.parents[3]
txt=(ROOT/"research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md").read_text()
S65o=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
po=solve_support(S65o,.6); add("n3 S65-original s=.6",3,.6,dist_from_p(po,3,.6),"original S65 exact strict-local KKT")
with open(P0/"n3_pstar_exact.json") as f: dp=json.load(f)
pstar=np.zeros(343); pstar[dp["support"]]=np.array([float(Fr(w)) for w in dp["weights"]])
add("n3 p* s=.6",3,.6,dist_from_p(pstar,3,.6),"s=.6 global candidate")
add("n3 H s=.6 (Hdef)",3,.6,dist_from_p(pH,3,.6),"s=.6 boundary KKT+SOSC non-global")
with open(P0/"n2_exact.json") as f: d2=json.load(f)
for r in d2["results"]:
    if r["name"]=="n2_s_3over5":
        p20=np.zeros(49); p20[r["support"]]=np.array(r["weights_float"]); d20=dist_from_p(p20,2,.6)
        add("n2 S20 s=.6",2,.6,d20,"s=.6 exact global candidate")
        add("n4 S20xS20 s=.6",4,.6,convolve(d20,d20),"product")
with open(P0/"n1_exact.json") as f: d1=json.load(f)
for r in d1["results"]:
    if abs(r["s_float"]-.6)<1e-12:
        mm=r["minimizers"][0]; p=np.zeros(7); p[mm["support"]]=np.array(mm["weights_float"]); add("n1 BranchA s=.6",1,.6,dist_from_p(p,1,.6),"n1 global exact"); break
# summaries
win=rows
out={"rows":rows,"kappa":kappa,"min_Sgap":min(rows,key=lambda r:r["Sgap"]),"min_Lambda":min(rows,key=lambda r:r["Lambda"]),
     "any_Sgap_le_zero":[r["label"] for r in rows if r["Sgap"]<=0],"any_Lambda_le_zero":[r["label"] for r in rows if r["Lambda"]<=0],
     "all_kappa_hold":all(r["Sgap_ge_kappa_mu"] for r in rows),
     "notes":"Sgap=E[log C(n,a)+a ln2]-mu ln(1/s), mu=E[a]=n Lambda, kappa=ln2-ln(1/u1)=ln(2u1); Sgap>=kappa*mu by C(n,a)>=1 and s>=u1; equality iff s=u1 and a in {0,n} a.s."}
with open(OUT/"sgap_table.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("kappa",kappa,"rows",len(rows),"all kappa hold",out["all_kappa_hold"],"any S<=0",out["any_Sgap_le_zero"])
print("min Sgap",out["min_Sgap"]["label"],out["min_Sgap"]["Sgap"],"min Lambda",out["min_Lambda"]["label"],out["min_Lambda"]["Lambda"])
for r in rows:
    print("%-22s n=%d s=%-4s mu=%.8f Lam=%.8f EL=%.8f target=%.8f Sgap=%.8f c=%.8f eqK=%s"%(
        r["label"],r["n"],("u1" if abs(r["s"]-u1)<1e-12 else str(r["s"])),r["mu"],r["Lambda"],r["E_L"],r["target_mu_ln1overs"],r["Sgap"],r["c_Sgap"],r["equality_kappa"]))
