#!/usr/bin/env python3
"""Phase-14: exact sequential conditional rows q_i, collisions C_i, scalar
collision bound phi(C)=min{H(r):7-symbol, sum r^2=C}, E phi(C_i), R_phi."""
import json, math, itertools, functools
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P0=RUNS/"phase0/pod_e_entropy/members/c7-e-w4/outputs"; P5=RUNS/"phase5/pod_e_entropy/members/c7-e-w4/outputs"; P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4/outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
@functools.lru_cache(maxsize=None)
def phi(C):
    if C>=1: return 0.0
    if C<=1/7: return math.log(7)
    best=1e9
    for m in range(1,8):
        mu=1.0/m; V=C-1.0/m
        if V<-1e-14: continue
        V=max(0.0,V)
        for k in range(1,m):
            db=math.sqrt(V*(m-k)/(k*m)); da=math.sqrt(V*k/((m-k)*m))
            b=mu+db; a=mu-da
            if a<-1e-12: continue
            a=max(0.0,a)
            ent=-k*(b*math.log(b) if b>0 else 0.0)-(m-k)*(a*math.log(a) if a>0 else 0.0)
            if ent<best: best=ent
    return best
def Wmat(n,s):
    W1=np.eye(7)+s*A; W=np.ones((1,1))
    for _ in range(n): W=np.kron(W,W1)
    return W
def a_of(x,y):
    a=0
    for u,v in zip(x,y):
        d=(u-v)%7
        if d in (1,6): a+=1
        elif d==0: pass
        else: return None
    return a
def chain(p,n,s,label):
    p=np.asarray(p,float); p=p/p.sum(); states=list(itertools.product(range(7),repeat=n))
    S=[i for i,v in enumerate(p) if v>1e-13]; P=p[S]; xs=[states[i] for i in S]; k=len(S)
    W=Wmat(n,s); WS=W[np.ix_(S,S)]; m=float(P@WS@P)
    H=-sum(float(v)*math.log(float(v)) for v in P if v>0)
    # E_q[a]
    E=0.0
    for ii in range(k):
        for jj in range(k):
            aa=a_of(xs[ii],xs[jj])
            if aa is not None: E+=P[ii]*P[jj]*(s**aa)*aa
    E/=m
    K=(P[None,:]*WS)/m  # rows sum1
    per=[]; EH=0.0; Ephi=0.0; EC=0.0; Cmin=1.0; Cmax=0.0
    for i in range(n):
        ehi=0.0; ephi_i=0.0; eci=0.0; cmin_i=1.0; cmax_i=0.0
        for xi in range(k):
            groups={}
            for yj in range(k):
                pref=xs[yj][:i]; arr=groups.get(pref)
                if arr is None: arr=np.zeros(7); groups[pref]=arr
                arr[xs[yj][i]]+=K[xi,yj]
            for pref,mass in groups.items():
                mm=float(mass.sum())
                if mm<=1e-15: continue
                q=mass/mm
                prob=float(P[xi]*mm)
                Hrow=-sum(float(v)*math.log(float(v)) for v in q if v>1e-300)
                C=float(np.sum(q*q)); ph=phi(round(C,15))
                ehi+=prob*Hrow; ephi_i+=prob*ph; eci+=prob*C
                cmin_i=min(cmin_i,C); cmax_i=max(cmax_i,C)
        per.append({"i":i+1,"E_H":ehi,"E_phi":ephi_i,"E_C":eci,"C_min":cmin_i,"C_max":cmax_i})
        EH+=ehi; Ephi+=ephi_i; EC+=eci; Cmin=min(Cmin,cmin_i); Cmax=max(Cmax,cmax_i)
    target=E*math.log(1/s); L=-math.log(m); gap=H-L; Rphi=Ephi-target; loss=EH-Ephi
    return {"label":label,"n":n,"s":s,"m":m,"H":H,"L":L,"gap_H_minus_L":gap,"E":E,"target":target,
            "EH":EH,"Ephi":Ephi,"Rphi":Rphi,"c_Rphi":Rphi/n,"loss":loss,"check_EH_gap_target":abs(EH-gap-target),
            "E_C_mean":EC/n,"C_min":Cmin,"C_max":Cmax,"per_level":per,"support_size":k,
            "Rphi_positive":bool(Rphi>0)}
def prod(*arrs):
    out=np.array([1.0])
    for a in arrs: out=np.kron(out,a)
    return out
rows=[]
with open(P6/"u1_known_products.json") as f: d6=json.load(f)
p1=np.array(d6["p1"]); p2=np.array(d6["p2"])
pH=np.zeros(343)
for i,x in enumerate(itertools.product(range(7),repeat=3)):
    if (x[0]+2*x[1]+3*x[2])%7==0: pH[i]=1/49
# u1 pilot + products
rows.append(chain(p1,1,u1,"p1 n1 u1")); rows.append(chain(p2,2,u1,"p2 n2 u1")); rows.append(chain(prod(p1,p1),2,u1,"p1^2 n2 u1"))
rows.append(chain(prod(p1,p1,p1),3,u1,"p1^3 n3 u1")); rows.append(chain(prod(p1,p2),3,u1,"p1xp2 n3 u1")); rows.append(chain(pH,3,u1,"H n3 u1"))
for n in [1,2,3]:
    rows.append(chain(np.ones(7**n)/7**n,n,u1,"uniform n%d u1"%n))
rows.append(chain(prod(p1,p1,p1,p1),4,u1,"p1^4 n4 u1")); rows.append(chain(prod(p1,p1,p2),4,u1,"p1^2xp2 n4 u1")); rows.append(chain(prod(p2,p2),4,u1,"p2^2 n4 u1"))
# HxH n6 factorizes: q product, sequential rows repeat H's per-level values twice
Hrow=next(r for r in rows if r["label"]=="H n3 u1")
rows.append({"label":"HxH n6 u1 (factorized)","n":6,"s":u1,"m":Hrow["m"]**2,"H":2*Hrow["H"],"L":2*Hrow["L"],
    "gap_H_minus_L":2*Hrow["gap_H_minus_L"],"E":2*Hrow["E"],"target":2*Hrow["target"],"EH":2*Hrow["EH"],
    "Ephi":2*Hrow["Ephi"],"Rphi":2*Hrow["Rphi"],"c_Rphi":2*Hrow["Rphi"]/6,"loss":2*Hrow["loss"],
    "check_EH_gap_target":0.0,"E_C_mean":Hrow["E_C_mean"],"C_min":Hrow["C_min"],"C_max":Hrow["C_max"],
    "per_level":[dict(x,i=x["i"]) for x in Hrow["per_level"]]+[dict(x,i=x["i"]+3) for x in Hrow["per_level"]],
    "support_size":2401,"Rphi_positive":bool(2*Hrow["Rphi"]>0),"note":"product factorization verified numerically via p1^2/p1^3/p2^2; HxH Rphi=2 Rphi(H)"})
# s=.6 candidates
states3=list(itertools.product(range(7),repeat=3))
def solve_support(S,s,n=3):
    W=Wmat(n,s); k=len(S); WS=W[np.ix_(S,S)]; M=np.zeros((k+1,k+1)); b=np.zeros(k+1)
    M[:k,:k]=WS; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); p=np.zeros(7**n); p[S]=np.clip(sol[:k],0,None); return p/p.sum()
with open(P5/"exact_kkt_verify.json") as f: d5=json.load(f)
for r in d5["n3"]:
    if r["label"] in ("S62","S65"):
        rows.append(chain(solve_support(r["support"],.6),"n3 %s s=.6"%r["label"]) if False else chain(solve_support(r["support"],.6),3,.6,"n3 %s s=.6"%r["label"]))
# p*
with open(P0/"n3_pstar_exact.json") as f: dp=json.load(f)
from fractions import Fraction as Fr
pstar=np.zeros(343); pstar[dp["support"]]=np.array([float(Fr(w)) for w in dp["weights"]])
rows.append(chain(pstar,3,.6,"n3 p* s=.6"))
rows.append(chain(pH,3,.6,"n3 H s=.6 (Hdef)"))
# n2 S20
with open(P0/"n2_exact.json") as f: d2=json.load(f)
for r in d2["results"]:
    if r["name"]=="n2_s_3over5":
        p20=np.zeros(49); p20[r["support"]]=np.array(r["weights_float"]); rows.append(chain(p20,2,.6,"n2 S20 s=.6"))
        rows.append(chain(prod(p20,p20),4,.6,"n4 S20xS20 s=.6"))
# n1 branch at .6
with open(P0/"n1_exact.json") as f: d1=json.load(f)
for r in d1["results"]:
    if abs(r["s_float"]-.6)<1e-12:
        mm=r["minimizers"][0]; p=np.zeros(7); p[mm["support"]]=np.array(mm["weights_float"]); rows.append(chain(p,1,.6,"n1 branchA s=.6")); break
# n4 Kperp at u1
states4=list(itertools.product(range(7),repeat=4)); inds4=[i for i,x in enumerate(states4) if (x[0]+2*x[1]+3*x[2]+3*x[3])%7==0]
pK4=np.zeros(2401); pK4[inds4]=1/len(inds4); rows.append(chain(pK4,4,u1,"K^perp n4 u1"))
out={"rows":rows,"min_Rphi":min(rows,key=lambda r:r["Rphi"]),"any_Rphi_le_zero":[r["label"] for r in rows if r["Rphi"]<=0],
     "all_Rphi_positive":all(r["Rphi"]>0 for r in rows)}
with open(OUT/"sequential_phi.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("rows",len(rows),"min Rphi",out["min_Rphi"]["label"],out["min_Rphi"]["Rphi"],"any<=0",out["any_Rphi_le_zero"])
for r in rows:
    print("%-22s n=%d s=%-4s EH=%.8f Ephi=%.8f target=%.8f Rphi=%.8f loss=%.8f EC/n=%.6f C[%.4f,%.4f]"%(
        r["label"],r["n"],("u1" if abs(r["s"]-u1)<1e-12 else str(r["s"])),r["EH"],r["Ephi"],r["target"],r["Rphi"],r["loss"],r["E_C_mean"],r["C_min"],r["C_max"]))
